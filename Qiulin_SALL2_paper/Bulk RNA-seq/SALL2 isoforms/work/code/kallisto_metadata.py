"""Read native Windows kallisto metadata without modifying its original file.

The Windows 0.51.1 executable emits unescaped backslashes in the single-line
`call` string of run_info.json. Encode only this raw command string correctly
before JSON parsing; all numeric metadata and the original file are unchanged.
"""

import json, re


def read_native_info(path):
    raw = path.read_text()
    repaired = re.sub(
        r'^(\s*"call"\s*:\s*)"(.*)"(\s*,?\s*)$',
        lambda m: m[1] + json.dumps(m[2]) + m[3],
        raw,
        flags=re.MULTILINE,
    )
    return json.loads(repaired)
