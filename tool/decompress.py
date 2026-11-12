#!/usr/bin/env python3
import gzip
import shutil
import sys

source, destination = sys.argv[1:3]
opener = gzip.open if source.endswith(".gz") else open
with opener(source, "rb") as inp, open(destination, "wb", buffering=1024 * 1024) as out:
    shutil.copyfileobj(inp, out, length=4 * 1024 * 1024)

