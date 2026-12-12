from pathlib import Path
import sys
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/'brox/ad742051/computations/A36'))
from check_strict_714_64 import *
U=(-1,2,3,5,7,17,43)
G=((-1,0,0),(5,1,0),(1,2,0),(1,0,1))
weights=(1,4,2,4,1)
