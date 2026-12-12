from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'046'))
from invariant import *
def table():
 actions=[]
 for s in [S,lift((1,2,0,1)),*Y[2:],lift((1,0,2,1))]:
    h=invx(s)
    M=np.array([coord(conjugate(h,x)) for x in X])
    v=[int(change(h,x)) for x in X] if len(actions)<5 else []
    actions.append([M.tolist(),v])
 return actions
if __name__=='__main__':print(json.dumps(table()))
