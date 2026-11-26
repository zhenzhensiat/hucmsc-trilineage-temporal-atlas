#!/usr/bin/env python3
"""Remove dangling drawing relationships from an openxlsx workbook."""
import os
import re
import sys
import zipfile


def clean_xlsx(path: str) -> None:
    tmp = path + ".tmp"
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            name = item.filename
            if "/worksheets/_rels/" in name and name.endswith(".rels"):
                text = data.decode("utf-8")
                text = re.sub(r"<Relationship[^>]*(?:drawing|vmlDrawing)[^>]*/>", "", text)
                data = text.encode("utf-8")
            elif re.match(r"xl/worksheets/sheet\d+[.]xml$", name):
                text = data.decode("utf-8")
                text = re.sub(r"<drawing[^>]*/>", "", text)
                data = text.encode("utf-8")
            zout.writestr(item, data)
    os.replace(tmp, path)


if __name__ == "__main__":
    clean_xlsx(sys.argv[1])
