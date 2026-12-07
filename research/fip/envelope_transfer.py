"""Compare envelope-derived offsets on the archived leave-delay-out folds."""
import json
import math
import sys
from pathlib import Path
from fixed_gate_delay import run


if __name__=='__main__':
    root=Path(__file__).parent
    source=json.loads((root/'finite_pulse_timing.json').read_text())
    gaussian,=[r['integral_correction'] for r in source if r['shape']=='gaussian' and r['tau']==.05]
    models={'gaussian':gaussian,'rectangle':4*.05/math.pi}
    print(json.dumps({name:dict(offset=offset,rows=run(Path(sys.argv[1]),offset))
                      for name,offset in models.items()},indent=2))
