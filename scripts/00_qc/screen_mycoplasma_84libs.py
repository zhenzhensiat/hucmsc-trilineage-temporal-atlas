#!/usr/bin/env python3
"""Screen paired-end RNA-seq libraries against a 9-species Mollicutes reference panel with human rRNA/mtDNA decoys."""

import argparse
import bisect
import concurrent.futures
import csv
import gzip
import json
import math
import os
import pathlib
import random
import re
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
REF_DIR = SCRIPT_DIR / "reference_panel"
PANEL_FA = REF_DIR / "mycoplasma_panel_9species.fa"
DECOY_FA = REF_DIR / "human_decoy_rRNA_mtDNA.fa"
RRNA_BED = REF_DIR / "mycoplasma_panel_rRNA.bed"
MANIFEST_CSV = REF_DIR / "panel_manifest.csv"

RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(RC_TABLE)[::-1]


def load_fasta(path: pathlib.Path):
    seqs = {}
    cur = None
    buf = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if cur is not None:
        seqs[cur] = "".join(buf).upper()
    return seqs


def load_rrna_bed(path: pathlib.Path):
    rrna = defaultdict(list)
    if not path.is_file():
        return rrna
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                rrna[parts[0]].append((int(parts[1]), int(parts[2])))
    for k in rrna:
        rrna[k].sort()
    return rrna


def overlaps_rrna(rrna_map, chrom: str, pos: int, length: int) -> bool:
    s0, e0 = pos, pos + length
    for s, e in rrna_map.get(chrom, ()):
        if s0 < e and e0 > s:
            return True
    return False


def is_low_complexity(seq: str) -> bool:
    n = len(seq)
    if n < 50:
        return True
    if "AAAAAAAAAAAAAAAAAAAAAAAAA" in seq or "TTTTTTTTTTTTTTTTTTTTTTTTT" in seq:
        return True
    counts = (seq.count("A"), seq.count("C"), seq.count("G"), seq.count("T"))
    if max(counts) > 0.78 * n:
        return True
    ent = 0.0
    for c in counts:
        if c > 0:
            p = c / n
            ent -= p * math.log2(p)
    return ent < 1.10


def discover_fastq_pairs(fastq_dir: pathlib.Path):
    found = {}
    pat = re.compile(
        r"^(Adipo|Osteo|Chondro)(4|7|14|21)d(C?)(\d+)_(R?)(1|2)\.(?:fq|fastq)\.gz$"
    )
    for p in fastq_dir.iterdir():
        if not p.is_file():
            continue
        m = pat.match(p.name)
        if m:
            lin, day, is_ctl, rep, _r, mate = m.groups()
            sample = f"{lin}{day}d{is_ctl}{rep}"
            found.setdefault(sample, {})[mate] = p

    if not found:
        gpat = re.compile(r"^(.+?)_(R?)(1|2)\.(?:fq|fastq)\.gz$")
        for p in sorted(fastq_dir.iterdir()):
            if not p.is_file():
                continue
            m = gpat.match(p.name)
            if m:
                sample, _r, mate = m.groups()
                found.setdefault(sample, {})[mate] = p

    lin_ord = {"Adipo": 0, "Osteo": 1, "Chondro": 2}
    day_ord = {4: 0, 7: 1, 14: 2, 21: 3}

    def sort_key(s):
        m = re.match(r"^(Adipo|Osteo|Chondro)(4|7|14|21)d(C?)(\d+)$", s)
        if m:
            lin, day, is_ctl, rep = m.groups()
            return (0, lin_ord[lin], day_ord[int(day)], 1 if is_ctl else 0, int(rep))
        return (1, s)

    ordered = []
    for s in sorted(found.keys(), key=sort_key):
        if "1" in found[s] and "2" in found[s]:
            ordered.append((s, found[s]["1"], found[s]["2"]))
    return ordered


def sample_metadata(sample: str):
    m = re.match(r"^(Adipo|Osteo|Chondro)(4|7|14|21)d(C?)(\d+)$", sample)
    if not m:
        return ("Unknown", "Unknown", "Unknown", sample)
    lin, day, is_ctl, rep = m.groups()
    lin_map = {"Adipo": "Adipogenic", "Osteo": "Osteogenic", "Chondro": "Chondrogenic"}
    return (lin_map[lin], "Control" if is_ctl else "Induced", f"{day}d", rep)


_G_MYCO_SEQS = None
_G_DECOY_SEQS = None
_G_RRNA_MAP = None
_G_SEED_IDX = None
_G_DECOY_KMERS = None
KMER_K = 23
SEED_STRIDE = 5


def _init_python_worker(panel_fa_str: str, decoy_fa_str: str, rrna_bed_str: str):
    global _G_MYCO_SEQS, _G_DECOY_SEQS, _G_RRNA_MAP, _G_SEED_IDX, _G_DECOY_KMERS
    _G_MYCO_SEQS = load_fasta(pathlib.Path(panel_fa_str))
    _G_DECOY_SEQS = load_fasta(pathlib.Path(decoy_fa_str)) if pathlib.Path(decoy_fa_str).is_file() else {}
    _G_RRNA_MAP = load_rrna_bed(pathlib.Path(rrna_bed_str))

    decoy_kmers = set()
    for seq in _G_DECOY_SEQS.values():
        rc = revcomp(seq)
        for s in (seq, rc):
            for i in range(0, len(s) - KMER_K + 1):
                km = s[i : i + KMER_K]
                if "N" not in km:
                    decoy_kmers.add(km)
    _G_DECOY_KMERS = decoy_kmers

    idx = defaultdict(list)
    for chrom, seq in _G_MYCO_SEQS.items():
        n = len(seq)
        for pos in range(0, n - KMER_K + 1, SEED_STRIDE):
            km = seq[pos : pos + KMER_K]
            if "N" in km or km in decoy_kmers:
                continue
            lst = idx[km]
            if len(lst) < 8:
                lst.append((chrom, pos))
    _G_SEED_IDX = dict(idx)


def _hamming_bounded(a: str, b: str, max_mm: int) -> int:
    if len(a) != len(b):
        return max_mm + 1
    mm = 0
    for ca, cb in zip(a, b):
        if ca != cb:
            mm += 1
            if mm > max_mm:
                return mm
    return mm


def _best_align_to_window(read: str, ref: str, center_start: int, search_pad: int, max_mm: int):
    rlen = len(read)
    ref_len = len(ref)
    lo = max(0, center_start - search_pad)
    hi = min(ref_len - rlen, center_start + search_pad)
    if lo > hi:
        return None
    best = None
    best_mm = max_mm + 1
    for probe_off in (15, 55, 95, rlen - 30):
        if probe_off < 0 or probe_off + 15 > rlen:
            continue
        pseq = read[probe_off : probe_off + 15]
        start_search = lo + probe_off
        end_search = hi + probe_off + 15
        pos = ref.find(pseq, start_search, end_search)
        while pos != -1:
            cand_start = pos - probe_off
            if 0 <= cand_start <= ref_len - rlen:
                mm = _hamming_bounded(read, ref[cand_start : cand_start + rlen], best_mm - 1)
                if mm < best_mm:
                    best_mm = mm
                    best = (cand_start, mm)
                    if mm <= 1:
                        return best
            pos = ref.find(pseq, pos + 1, end_search)
    return best


def _verify_pair_on_panel(r1: str, r2: str, max_mm_rate: float = 0.08):
    idx = _G_SEED_IDX
    decoy_kmers = _G_DECOY_KMERS
    r1_len = len(r1)
    r2_len = len(r2)
    if r1_len < 60 or r2_len < 60:
        return None

    if (
        r1[20 : 20 + KMER_K] in decoy_kmers
        or r1[65 : 65 + KMER_K] in decoy_kmers
        or r1[110 : 110 + KMER_K] in decoy_kmers
    ):
        return ("HUMAN_DECOY", 0, 0, 0, 0, False, True)

    probe_offsets = (20, 21, 22, 23, 24, 58, 59, 60, 61, 62, 96, 97, 98, 99, 100)
    r1_rc = None
    candidates = []

    for strand, seq in ((0, r1), (1, None)):
        if strand == 1:
            r1_rc = revcomp(r1)
            seq = r1_rc
        for off in probe_offsets:
            if off + KMER_K > r1_len:
                continue
            hits = idx.get(seq[off : off + KMER_K])
            if hits:
                for chrom, gpos in hits:
                    cand_start = gpos - off
                    candidates.append((chrom, strand, cand_start))
                break

    if not candidates:
        return None

    if is_low_complexity(r1) or is_low_complexity(r2):
        return None

    max_mm1 = max(2, int(r1_len * max_mm_rate))
    max_mm2 = max(2, int(r2_len * max_mm_rate))
    r2_rc = revcomp(r2)
    seen = set()
    best_hit = None
    best_score = 10**9

    for chrom, strand, cand_start in candidates:
        key = (chrom, strand, cand_start)
        if key in seen:
            continue
        seen.add(key)
        ref = _G_MYCO_SEQS[chrom]
        if cand_start < 0 or cand_start + r1_len > len(ref):
            continue
        seq1 = r1 if strand == 0 else r1_rc
        mm1 = _hamming_bounded(seq1, ref[cand_start : cand_start + r1_len], max_mm1)
        if mm1 > max_mm1:
            continue

        if strand == 0:
            seq2 = r2_rc
            mate_res = _best_align_to_window(seq2, ref, cand_start + 350, 450, max_mm2)
            if mate_res is None:
                continue
            pos2, mm2 = mate_res
            insert = (pos2 + r2_len) - cand_start
            if not (40 <= insert <= 1200):
                continue
        else:
            seq2 = r2
            mate_res = _best_align_to_window(seq2, ref, cand_start - 350, 450, max_mm2)
            if mate_res is None:
                continue
            pos2, mm2 = mate_res
            insert = (cand_start + r1_len) - pos2
            if not (40 <= insert <= 1200):
                continue

        if (
            r2[20 : 20 + KMER_K] in decoy_kmers
            or r2[65 : 65 + KMER_K] in decoy_kmers
            or r2[110 : 110 + KMER_K] in decoy_kmers
        ):
            return ("HUMAN_DECOY", 0, 0, 0, 0, False, True)

        tot_mm = mm1 + mm2
        if tot_mm < best_score:
            is_r = overlaps_rrna(_G_RRNA_MAP, chrom, cand_start, r1_len) or overlaps_rrna(
                _G_RRNA_MAP, chrom, pos2, r2_len
            )
            best_score = tot_mm
            best_hit = (chrom, cand_start, pos2, mm1, mm2, is_r, False)

    return best_hit


def _screen_one_library_python(args):
    sample, r1_str, r2_str, max_pairs, cache_file_str = args
    cache_path = pathlib.Path(cache_file_str)
    if cache_path.is_file():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    t0 = time.time()
    n_pairs = 0
    human_decoy_hits = 0
    rrna_hits = 0
    non_rrna_hits = 0
    species_non_rrna = Counter()
    species_total = Counter()
    species_bins = defaultdict(set)
    cand_fasta = []

    with gzip.open(r1_str, "rt", encoding="ascii", errors="ignore") as f1, gzip.open(
        r2_str, "rt", encoding="ascii", errors="ignore"
    ) as f2:
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline().rstrip("\r\n")
            f1.readline()
            f1.readline()

            h2 = f2.readline()
            s2 = f2.readline().rstrip("\r\n")
            f2.readline()
            f2.readline()

            n_pairs += 1
            res = _verify_pair_on_panel(s1, s2)
            if res is not None:
                chrom, p1, p2, mm1, mm2, is_r, is_hum = res
                if is_hum:
                    human_decoy_hits += 1
                else:
                    sp = chrom.split("|")[0]
                    species_total[sp] += 1
                    if is_r:
                        rrna_hits += 1
                    else:
                        non_rrna_hits += 1
                        species_non_rrna[sp] += 1
                        for bp in range(p1 // 100, (p1 + len(s1)) // 100 + 1):
                            species_bins[sp].add(bp)
                        for bp in range(p2 // 100, (p2 + len(s2)) // 100 + 1):
                            species_bins[sp].add(bp)
                        if len(cand_fasta) < 50:
                            rid = h1[1:].split()[0]
                            cand_fasta.append(
                                f">{sample}|{rid}|R1|{sp}|pos={p1}|mm={mm1}\n{s1}\n"
                                f">{sample}|{rid}|R2|{sp}|pos={p2}|mm={mm2}\n{s2}\n"
                            )
            if max_pairs > 0 and n_pairs >= max_pairs:
                break

    elapsed = round(time.time() - t0, 1)
    out = {
        "sample": sample,
        "pairs_screened": n_pairs,
        "total_panel_pairs": rrna_hits + non_rrna_hits,
        "non_rRNA_pairs": non_rrna_hits,
        "rRNA_pairs": rrna_hits,
        "human_decoy_filtered": human_decoy_hits,
        "species_non_rrna": dict(species_non_rrna),
        "species_total": dict(species_total),
        "species_bins_100bp": {sp: len(b) for sp, b in species_bins.items()},
        "candidate_fasta": "".join(cand_fasta),
        "seconds": elapsed,
        "engine": "python_seed_verify",
    }
    cache_path.write_text(json.dumps(out), encoding="utf-8")
    return out


def run_synthetic_self_test():
    _init_python_worker(str(PANEL_FA), str(DECOY_FA), str(RRNA_BED))
    rng = random.Random(20261122)
    bases = "ACGT"

    def mutate(seq, rate=0.01):
        out = list(seq)
        for i in range(len(out)):
            if rng.random() < rate:
                out[i] = rng.choice([b for b in bases if b != out[i]])
        return "".join(out)

    pos_total = 0
    pos_detected = 0
    pos_non_rrna_detected = 0
    for chrom, seq in _G_MYCO_SEQS.items():
        n = len(seq)
        for _ in range(20):
            ins = rng.randint(200, 450)
            start = rng.randint(1000, n - ins - 1000)
            frag = seq[start : start + ins]
            r1 = mutate(frag[:150], 0.01)
            r2 = mutate(revcomp(frag[-150:]), 0.01)
            if rng.random() < 0.5:
                r1, r2 = r2, r1
            pos_total += 1
            res = _verify_pair_on_panel(r1, r2)
            if res is not None and not res[6]:
                pos_detected += 1
                if not res[5]:
                    pos_non_rrna_detected += 1

    neg_total = 0
    neg_fp = 0
    for chrom, seq in _G_DECOY_SEQS.items():
        n = len(seq)
        for _ in range(100):
            ins = rng.randint(200, 450)
            start = rng.randint(100, n - ins - 100)
            frag = seq[start : start + ins]
            r1 = mutate(frag[:150], 0.01)
            r2 = mutate(revcomp(frag[-150:]), 0.01)
            neg_total += 1
            res = _verify_pair_on_panel(r1, r2)
            if res is not None and not res[6]:
                neg_fp += 1

    print(
        f"[SELF-TEST] Positive spike-ins (9 species, 1% error): "
        f"{pos_detected}/{pos_total} ({100*pos_detected/pos_total:.1f}%) detected "
        f"(non-rRNA: {pos_non_rrna_detected}/{pos_total})",
        flush=True,
    )
    print(
        f"[SELF-TEST] Negative human 45S rRNA + mtDNA decoys:   "
        f"{neg_fp}/{neg_total} ({100*neg_fp/neg_total:.1f}%) false positives",
        flush=True,
    )
    assert pos_detected >= int(0.95 * pos_total), "Self-test sensitivity below 95%"
    assert neg_fp == 0, "Self-test had false positives on human decoy"
    return {
        "pos_detected": pos_detected,
        "pos_total": pos_total,
        "neg_fp": neg_fp,
        "neg_total": neg_total,
    }


def run_bowtie2_library(sample, r1_path, r2_path, bt2_idx, rrna_map, threads, cache_path, max_pairs=0):
    if cache_path.is_file():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    t0 = time.time()
    cmd = [
        "bowtie2", "-x", str(bt2_idx),
        "-1", str(r1_path), "-2", str(r2_path),
        "--end-to-end", "--no-mixed", "--no-discordant",
        "-I", "40", "-X", "1200",
        "--score-min", "L,0,-0.25",
        "--no-unal", "--no-hd",
        "-p", str(threads),
    ]
    if max_pairs > 0:
        cmd.extend(["-u", str(max_pairs)])

    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    human_decoy_hits = 0
    rrna_hits = 0
    non_rrna_hits = 0
    species_non_rrna = Counter()
    species_total = Counter()
    species_bins = defaultdict(set)
    cand_fasta = []

    pair_buf = {}
    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 11:
            continue
        qname, flag, rname, pos, mapq, _cigar, _rnext, _pnext, _tlen, seq = (
            parts[0], int(parts[1]), parts[2], int(parts[3]) - 1, int(parts[4]),
            parts[5], parts[6], parts[7], parts[8], parts[9]
        )
        if flag & 0x900:
            continue
        is_r1 = bool(flag & 0x40)
        pair_buf.setdefault(qname, {})[1 if is_r1 else 2] = (rname, pos, seq)
        if len(pair_buf[qname]) == 2:
            m1 = pair_buf[qname][1]
            m2 = pair_buf[qname][2]
            del pair_buf[qname]
            chrom = m1[0]
            if chrom.startswith("Human_"):
                human_decoy_hits += 1
                continue
            if is_low_complexity(m1[2]) or is_low_complexity(m2[2]):
                continue
            sp = chrom.split("|")[0]
            species_total[sp] += 1
            is_r = overlaps_rrna(rrna_map, chrom, m1[1], len(m1[2])) or overlaps_rrna(
                rrna_map, chrom, m2[1], len(m2[2])
            )
            if is_r:
                rrna_hits += 1
            else:
                non_rrna_hits += 1
                species_non_rrna[sp] += 1
                for bp in range(m1[1] // 100, (m1[1] + len(m1[2])) // 100 + 1):
                    species_bins[sp].add(bp)
                for bp in range(m2[1] // 100, (m2[1] + len(m2[2])) // 100 + 1):
                    species_bins[sp].add(bp)
                if len(cand_fasta) < 50:
                    cand_fasta.append(
                        f">{sample}|{qname}|R1|{sp}|pos={m1[1]}\n{m1[2]}\n"
                        f">{sample}|{qname}|R2|{sp}|pos={m2[1]}\n{m2[2]}\n"
                    )

    stderr_txt = proc.stderr.read()
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"bowtie2 failed on {sample}: {stderr_txt}")

    m_tot = re.search(r"(\d+)\s+reads;\s+of these:", stderr_txt)
    n_pairs = int(m_tot.group(1)) if m_tot else 0
    elapsed = round(time.time() - t0, 1)
    out = {
        "sample": sample,
        "pairs_screened": n_pairs,
        "total_panel_pairs": rrna_hits + non_rrna_hits,
        "non_rRNA_pairs": non_rrna_hits,
        "rRNA_pairs": rrna_hits,
        "human_decoy_filtered": human_decoy_hits,
        "species_non_rrna": dict(species_non_rrna),
        "species_total": dict(species_total),
        "species_bins_100bp": {sp: len(b) for sp, b in species_bins.items()},
        "candidate_fasta": "".join(cand_fasta),
        "seconds": elapsed,
        "engine": "bowtie2",
    }
    cache_path.write_text(json.dumps(out), encoding="utf-8")
    return out


def main():
    global REF_DIR, PANEL_FA, DECOY_FA, RRNA_BED, MANIFEST_CSV
    ap = argparse.ArgumentParser(
        description="Screen all 84 hUC-MSC bulk RNA-seq libraries for Mycoplasma/Acholeplasma sequences."
    )
    ap.add_argument("--fastq-dir", required=True, help="Directory containing the 168 paired-end .fq.gz files")
    ap.add_argument("--ref-dir", default=str(REF_DIR), help="Directory containing 9-species Mollicutes panel FASTA, human decoy FASTA, and rRNA BED")
    ap.add_argument("--out-dir", default=str(SCRIPT_DIR / "results"), help="Output results directory")
    ap.add_argument(
        "--engine", choices=["auto", "bowtie2", "python"], default="auto",
        help="Alignment engine (default: auto, uses bowtie2 if on PATH, else built-in Python)"
    )
    ap.add_argument(
        "--max-pairs", type=int, default=-1,
        help="Max read pairs per library (-1 = auto: 0/all for bowtie2, 1000000 for Python)"
    )
    ap.add_argument("--workers", type=int, default=max(1, min(8, (os.cpu_count() or 4) // 2)),
                    help="Number of parallel workers (Python mode) or threads (bowtie2 mode)")
    args = ap.parse_args()

    fastq_dir = pathlib.Path(args.fastq_dir)
    out_dir = pathlib.Path(args.out_dir)
    cache_dir = out_dir / "per_sample_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    REF_DIR = pathlib.Path(args.ref_dir)
    PANEL_FA = REF_DIR / "mycoplasma_panel_9species.fa"
    DECOY_FA = REF_DIR / "human_decoy_rRNA_mtDNA.fa"
    RRNA_BED = REF_DIR / "mycoplasma_panel_rRNA.bed"
    MANIFEST_CSV = REF_DIR / "panel_manifest.csv"
    assert PANEL_FA.is_file(), f"Missing reference panel FASTA: {PANEL_FA}"
    pairs = discover_fastq_pairs(fastq_dir)
    if not pairs:
        print(f"ERROR: No paired-end FASTQ files found in {fastq_dir}", file=sys.stderr)
        sys.exit(1)
    print(f"Discovered {len(pairs)} paired-end libraries in {fastq_dir}.", flush=True)

    myco_seqs = load_fasta(PANEL_FA)
    sp_lengths = {k.split("|")[0]: len(v) for k, v in myco_seqs.items()}
    sp_list = list(sp_lengths.keys())
    rrna_map = load_rrna_bed(RRNA_BED)

    has_bt2 = bool(shutil.which("bowtie2") and shutil.which("bowtie2-build"))
    engine = ("bowtie2" if has_bt2 else "python") if args.engine == "auto" else args.engine
    if engine == "bowtie2" and not has_bt2:
        print("bowtie2 not found on PATH; falling back to built-in Python engine.", flush=True)
        engine = "python"

    max_pairs = args.max_pairs
    if max_pairs < 0:
        max_pairs = 0 if engine == "bowtie2" else 1_000_000

    print(
        f"Engine: {engine} | max_pairs/library: {'ALL (100%)' if max_pairs == 0 else f'{max_pairs:,}'} | "
        f"workers/threads: {args.workers}",
        flush=True,
    )

    self_test = run_synthetic_self_test()

    t_all = time.time()
    results = []

    if engine == "bowtie2":
        combined_fa = out_dir / "combined_panel_plus_decoy.fa"
        bt2_idx = out_dir / "bt2_index" / "myco9_decoy"
        bt2_idx.parent.mkdir(parents=True, exist_ok=True)
        if not (bt2_idx.parent / "myco9_decoy.1.bt2").is_file():
            with open(combined_fa, "wb") as fout:
                fout.write(PANEL_FA.read_bytes())
                if DECOY_FA.is_file():
                    fout.write(DECOY_FA.read_bytes())
            subprocess.run(["bowtie2-build", str(combined_fa), str(bt2_idx)], check=True)
        for i, (sample, r1, r2) in enumerate(pairs, 1):
            cpath = cache_dir / f"{sample}.json"
            r = run_bowtie2_library(sample, r1, r2, bt2_idx, rrna_map, args.workers, cpath, max_pairs)
            rpm = 1e6 * r["non_rRNA_pairs"] / max(r["pairs_screened"], 1)
            print(
                f"[{i:2d}/{len(pairs)}] {sample:15s} | pairs={r['pairs_screened']:10,d} | "
                f"non-rRNA={r['non_rRNA_pairs']:4d} ({rpm:6.2f} RPM) | rRNA={r['rRNA_pairs']:4d} | {r['seconds']}s",
                flush=True,
            )
            results.append(r)
    else:
        job_args = [
            (sample, str(r1), str(r2), max_pairs, str(cache_dir / f"{sample}.json"))
            for sample, r1, r2 in pairs
        ]
        with concurrent.futures.ProcessPoolExecutor(
            max_workers=args.workers,
            initializer=_init_python_worker,
            initargs=(str(PANEL_FA), str(DECOY_FA), str(RRNA_BED)),
        ) as ex:
            fut_to_idx = {ex.submit(_screen_one_library_python, ja): i for i, ja in enumerate(job_args)}
            done_map = {}
            done_n = 0
            for fut in concurrent.futures.as_completed(fut_to_idx):
                i = fut_to_idx[fut]
                r = fut.result()
                done_map[i] = r
                done_n += 1
                rpm = 1e6 * r["non_rRNA_pairs"] / max(r["pairs_screened"], 1)
                print(
                    f"[{done_n:2d}/{len(pairs)}] {r['sample']:15s} | pairs={r['pairs_screened']:9,d} | "
                    f"non-rRNA={r['non_rRNA_pairs']:4d} ({rpm:6.2f} RPM) | rRNA={r['rRNA_pairs']:4d} | {r['seconds']}s",
                    flush=True,
                )
            results = [done_map[i] for i in range(len(job_args))]

    tbl_path = out_dir / "Table_Mycoplasma_Screen_84libs.csv"
    mat_path = out_dir / "Mycoplasma_Screen_PerSpecies_Matrix.csv"
    cand_path = out_dir / "candidate_mycoplasma_pairs.fa"
    sum_path = out_dir / "Mycoplasma_Screen_Summary.txt"

    table_rows = []
    mat_rows = []
    all_cand = []

    for r in results:
        sample = r["sample"]
        lin, trt, day, rep = sample_metadata(sample)
        n_sc = max(r["pairs_screened"], 1)
        tot_rpm = round(1e6 * r["total_panel_pairs"] / n_sc, 3)
        non_rpm = round(1e6 * r["non_rRNA_pairs"] / n_sc, 3)

        sp_counts = r["species_non_rrna"]
        sp_bins = r["species_bins_100bp"]
        if sp_counts:
            top_sp = max(sp_counts.items(), key=lambda kv: kv[1])[0]
            top_breadth = round(100.0 * (sp_bins.get(top_sp, 0) * 100.0) / sp_lengths[top_sp], 4)
        else:
            top_sp = "none"
            top_breadth = 0.0

        if non_rpm >= 100.0:
            status = "Positive (>=100 non-rRNA RPM)"
        elif non_rpm >= 10.0:
            status = "Borderline (10-100 non-rRNA RPM)"
        else:
            status = "Not detected (<10 non-rRNA RPM)"

        table_rows.append({
            "sample": sample,
            "lineage": lin,
            "treatment": trt,
            "time": day,
            "replicate": rep,
            "engine": r["engine"],
            "pairs_screened": r["pairs_screened"],
            "total_panel_pairs": r["total_panel_pairs"],
            "total_panel_RPM": tot_rpm,
            "non_rRNA_pairs": r["non_rRNA_pairs"],
            "non_rRNA_RPM": non_rpm,
            "rRNA_pairs": r["rRNA_pairs"],
            "human_decoy_filtered": r["human_decoy_filtered"],
            "n_species_non_rRNA": len(sp_counts),
            "top_species": top_sp,
            "top_species_breadth_pct": top_breadth,
            "status": status,
        })
        mrow = {"sample": sample, "pairs_screened": r["pairs_screened"]}
        for sp in sp_list:
            mrow[sp] = sp_counts.get(sp, 0)
        mat_rows.append(mrow)
        if r.get("candidate_fasta"):
            all_cand.append(r["candidate_fasta"])

    with open(tbl_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table_rows[0].keys()))
        w.writeheader()
        w.writerows(table_rows)

    with open(mat_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mat_rows[0].keys()))
        w.writeheader()
        w.writerows(mat_rows)

    cand_path.write_text("".join(all_cand), encoding="utf-8")

    total_pairs_all = sum(r["pairs_screened"] for r in table_rows)
    max_non_rpm = max(r["non_rRNA_RPM"] for r in table_rows)
    med_non_rpm = sorted(r["non_rRNA_RPM"] for r in table_rows)[len(table_rows) // 2]
    max_tot_rpm = max(r["total_panel_RPM"] for r in table_rows)
    n_pos = sum(1 for r in table_rows if r["non_rRNA_RPM"] >= 100.0)
    n_bord = sum(1 for r in table_rows if 10.0 <= r["non_rRNA_RPM"] < 100.0)
    n_neg = sum(1 for r in table_rows if r["non_rRNA_RPM"] < 10.0)
    n_zero = sum(1 for r in table_rows if r["non_rRNA_pairs"] == 0)
    ost_late = [r for r in table_rows if r["lineage"] == "Osteogenic" and r["treatment"] == "Induced" and r["time"] in ("14d", "21d")]
    ost_late_max = max((r["non_rRNA_RPM"] for r in ost_late), default=0.0)

    summary_txt = (
        f" 84-Library Computational Mycoplasma / Acholeplasma Screen Summary \n"
        f"Engine:                         {engine}\n"
        f"Reference panel:                9 complete Mollicutes genomes (M. hyorhinis, M. arginini, M. orale,\n"
        f"                                M. fermentans, M. hominis, M. salivarium, M. genitalium, M. pneumoniae, A. laidlawii)\n"
        f"Synthetic positive self-test:   {self_test['pos_detected']}/{self_test['pos_total']} "
        f"({100*self_test['pos_detected']/self_test['pos_total']:.1f}%) detected\n"
        f"Human decoy negative self-test: {self_test['neg_fp']}/{self_test['neg_total']} false positives\n"
        f"Libraries screened:             {len(table_rows)}\n"
        f"Total read pairs screened:      {total_pairs_all:,}\n"
        f"Zero non-rRNA hit libraries:    {n_zero}/{len(table_rows)}\n"
        f"Negative (<10 non-rRNA RPM):    {n_neg}/{len(table_rows)}\n"
        f"Borderline (10-100 RPM):        {n_bord}/{len(table_rows)}\n"
        f"Positive (>=100 RPM):           {n_pos}/{len(table_rows)}\n"
        f"Non-rRNA RPM (median / max):    {med_non_rpm:.3f} / {max_non_rpm:.3f}\n"
        f"Total panel RPM (max):          {max_tot_rpm:.3f}\n"
        f"Osteogenic 14-21d induced max:  {ost_late_max:.3f} non-rRNA RPM (n={len(ost_late)})\n"
        f"Total runtime:                  {(time.time() - t_all)/60:.1f} min\n"
        f"\nOutputs:\n"
        f"  {tbl_path}\n"
        f"  {mat_path}\n"
        f"  {cand_path}\n"
    )
    sum_path.write_text(summary_txt, encoding="utf-8")
    print("\n" + summary_txt, flush=True)


if __name__ == "__main__":
    main()
