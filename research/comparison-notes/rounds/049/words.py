import ast,sys
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'046'))
import invariant as h
def parse():
 for line in (base/'044/read.txt').read_text().splitlines():
    if line.startswith('word '):
        place,gk=line.split(' g ')
        g,k=gk.split(' base ')[0].split(' k ')
        yield place.split(" (")[0][5:],(ast.literal_eval(g),h.np.array(ast.literal_eval(k)))
L=list(parse())
gens=dict(zip('STACD',h.Y))
gens.update(zip('012345',[x for _,x in L]))
labels=['BD','T','B','B','B','TD']
def powers(x):
 e=1 if h.det(x[0],4)==1 else -1
 return [(e*h.change(h.invx(x),n)+1)%4-1 for n in h.X]
def flip(word):return word[::-1].swapcase()
relations=['SCsc','TAta','TCtc','ACac','ST'*4]
word='012345'+''.join(map(flip,relations))
if __name__=='__main__':
 for j,x in gens.items():print(j,h.red(x[0],8),powers(x))
 print(word)
