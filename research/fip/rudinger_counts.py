"""Validated no_Iz count table for Zenodo 5146074."""
import hashlib
import re
import zipfile
import numpy as np

def read_counts(archive):
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    assert digest == "e3735bfc0d279f4bb9c477297610e686f098f64dc20c6c80b6c0b86d3414e794"
    with zipfile.ZipFile(archive) as source:
        member, = [name for name in source.namelist() if name.endswith("no_Iz.txt")]
        header, *lines = source.read(member).decode().splitlines()
    delays = list(map(int, re.findall(r"delay_(\d+) 0 count", header)))
    counts = {}
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        label, *values = line.split()
        word = "".join(re.findall(r"G([ixy])", label))
        assert re.sub(r"[(){}]", "", label) == "".join("G"+g for g in word)
        arr = np.asarray(values, dtype=int).reshape(len(delays), 2)
        assert np.all(arr >= 0) and np.all(arr.sum(axis=1)>0)
        if word in counts:
            assert np.array_equal(counts[word], arr)
        counts[word] = arr
    return digest, member, delays, counts
