"""Inspect downloaded ZIP ranges without loading serialized Python objects."""
import collections
import hashlib
import json
import pickletools
import struct
import sys
import zlib
from pathlib import Path


def audit(directory):
    data = (directory / 'directory.bin').read_bytes()
    cursor = 0
    roots = collections.Counter()
    chosen = {}
    filenames = {
        'data/CHAR/T2_data.pkl': 'T2',
        'data/CHAR/T1_data.pkl': 'T1',
        'data/CHAR/Rabi_amp.pkl': 'Rabi',
        'data/DC_IQPE_EXP/calibration_data.pkl': 'calibration',
    }
    while data[cursor:cursor+4] == b'PK\x01\x02':
        fields = struct.unpack_from('<4s6H3I5H2I', data, cursor)
        name_len, extra_len, comment_len = fields[10:13]
        name = data[cursor+46:cursor+46+name_len].decode()
        cursor += 46 + name_len + extra_len + comment_len
        roots['/'.join(name.split('/')[:2])] += 1
        if name not in filenames:
            continue
        member = (directory / (filenames[name] + '.member')).read_bytes()
        header = struct.unpack_from('<4s5H3I2H', member)
        assert header[0] == b'PK\x03\x04'
        assert member[30:30+header[-2]].decode() == name
        start = 30 + header[-2] + header[-1]
        payload = zlib.decompress(member[start:start+fields[8]], -15)
        assert len(payload) == fields[9]
        assert zlib.crc32(payload) == fields[7]
        strings = [arg for op, arg, _ in pickletools.genops(payload)
                   if op.name in ('SHORT_BINUNICODE', 'BINUNICODE')]
        chosen[name] = dict(offset=fields[-1], compressed=fields[8],
                            size=len(payload), crc32=f'{fields[7]:08x}',
                            sha256=hashlib.sha256(payload).hexdigest(), strings=strings)
    assert cursor == 37112143
    return dict(entries=sum(roots.values()), roots=dict(roots), members=chosen)


if __name__ == '__main__':
    print(json.dumps(audit(Path(sys.argv[1])), indent=2))
