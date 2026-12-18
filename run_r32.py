import json
from pathlib import Path
from r32_predictions import benchmark
if __name__=='__main__':
    p=Path(__file__).with_name('results_r32.json')
    p.write_text(json.dumps(benchmark(),indent=2,allow_nan=False)+'\n')
    print(p)
