"""Emit the negation of the finite exponent lemma, with exact real arithmetic."""
import sys

def add(terms):
    return '(+ '+' '.join(terms)+')'

def require(test):
    print('(assert '+test+')')

def both_fail(base,free,cost,gain):
    # Estimated exponent is max(base+cost-free, base-gain).
    require(f'(or (> (- (+ {base} {cost}) {free}) bound) (> (- {base} {gain}) bound))')

def main(mode):
    assert mode in ['full','no-mix','no-arch']
    print('(set-logic QF_LRA)')
    print('(define-fun bound () Real (/ 7 9))')
    for i in '123':
        for j in range(1,6):
            print(f'(declare-const b{i}_{j} Real)')
            require(f'(>= b{i}_{j} 0)')
        print(f'(define-fun r{i} () Real '+add(f'b{i}_{j}' for j in range(1,6))+')')
        require('(<= '+add(f'(* {j} b{i}_{j})' for j in range(1,6))+' 1)')
    require('(<= r1 r2)')
    require('(<= r2 r3)')
    require('(> (- 3 r1 (* 2 r2) (* 2 r3)) bound)')
    require('(> (+ r1 r2) bound)')
    for k in '321':
        i,j='123'.replace(k,'')
        base=f'(+ r{i} r{j})'
        for l in range(1,5):
            free=f'(+ b{i}_{l} b{j}_{l})'
            for u in range(2,6):
                both_fail(base,free,f'b{k}_{u}',f'(* {u-1} b{k}_{u})')
            if mode!='no-arch':
                small=add(f'(* {v} b{k}_{v})' for v in range(1,5))
                both_fail(base,free,f'b{k}_5',f'(- 1 {small} b{k}_5)')
                both_fail(base,free,f'(- r{k} b{k}_1)',f'(- 1 r{k})')
        if mode!='no-mix':
            squares=f'(+ b{i}_2 b{j}_2 b{i}_4 b{j}_4)'
            excess=f'(+ b{i}_4 b{j}_4)'
            for u in [2,3]:
                both_fail(base,squares,f'b{k}_{u}',f'(- (* {u-1} b{k}_{u}) {excess})')
    print('(check-sat)')

if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else 'full')
