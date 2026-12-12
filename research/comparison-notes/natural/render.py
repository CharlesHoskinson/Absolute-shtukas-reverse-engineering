"""Print controlled-English counterparts of the original Lean statements."""
from pathlib import Path
import re, textwrap
simple={'ℕ':'Nat','ℤ':'Int','ℝ':'Real','ℂ':'Complex','ℚ':'Rat','Nat':'Nat','Int':'Int','Real':'Real'}
def split(s):
    depth=0
    for i,c in enumerate(s):
        depth+=int(c in '([{⟨')-int(c in ')]}⟩')
        if c==':' and depth==0:return s[:i].strip(),s[i+1:].strip()
    raise ValueError(s)
def math(s):
    return '⟬'+re.sub(r'\s*\^\s*(?=[\w(])',' ^ ',s.strip())+'⟭'
def phrase(s):
    if re.fullmatch(r'[\w]+\s*(?:=|≠|≤|≥|<|>)\s*[\w]+',s):return s
    if not re.search('[∀∃∧∨→↔¬:]', s):
        parts=re.split(r'([=≠≤≥<>∣])',s)
        if len(parts)==3:
            a,op,b=parts
            if a.count('(')==a.count(')') and a.count('[')==a.count(']'):
                return math(a)+' '+op+' '+math(b)
    if s.startswith('∀ ') and len(s)>85:
        s=re.sub(r' (?=\([\w₀-₉]+ : )', '\n    ', s)
        s=s.replace('), ', '),\n    ', 1)
    elif len(s)>85:
        s=textwrap.fill(s, width=84, subsequent_indent="    ", break_long_words=False,break_on_hyphens=False)
    return math(s)+" is true"
def binders(s,goal):
    # Proof names in nondependent hypotheses need no occurrences in the conclusion.
    chars=list(s)
    depth=0
    start=0
    for i,c in enumerate(s):
        if depth==0 and c=='(':start=i
        depth+=int(c in '({[')-int(c in ')}]')
        if depth==0 and c==')' and s[start]=='(':
            m=re.match(r'\(([\w\x27]+)\s*:',s[start:i])
            if m and not m[1].startswith('_') and not re.search(r'(?<![\w\x27])'+re.escape(m[1])+r'(?![\w\x27])',s[i+1:]+' '+goal):
                chars[start+1]='_'+chars[start+1]
    return ''.join(chars)
def render(s,section,tail):
    s=' '.join(s.split())
    name,body=s.split(' ',1)
    ref=('' if section else '@')+'«'+name+'»'
    if path.stem=='Decoder':ref='«'+name+'» S T'
    args,goal=split(body)
    quant=[]
    while args.startswith('('):
        m=re.match(r'\(([\w\s]+?)\s*:\s*(ℕ|ℤ|ℝ|ℂ|ℚ|Nat|Int|Real)\)',args)
        if not m:break
        quant.append(', '.join(m[1].split())+' : '+simple[m[2]])
        args=args[m.end():].strip()
    prefix='For all '+' and '.join(quant)+',\n  ' if quant else ''
    conditions=[]
    while args.startswith('('):
        depth=0
        for i,c in enumerate(args):
            depth+=(c=='(')-(c==')')
            if not depth:break
        label,prop=split(args[1:i])
        if ' ' in label or not re.search('[=≠≤≥<>∣∧∨]',prop) or re.search(r'\b'+re.escape(label)+r'\b',args[i+1:]+' '+goal):break
        conditions.append(phrase(prop))
        args=args[i+1:].strip()
    if args:goal='∀ '+binders(args,goal)+', '+goal
    if conditions:prefix+='if '+', then\n  if '.join(conditions)+',\n  then '
    reason="exact "+ref
    tactic=re.match(r"\s*by (ring|omega|linarith)[ \t]*$",tail,re.M)
    if tactic:
        reason="(intros; "+tactic[1]+")" if any((quant,conditions,args)) else tactic[1]
    if path.stem=="MinimalLayer" and name=="coefficient":
        reason="""(intro ι s v B m h
            rw [norm_div, Complex.norm_natCast]
            apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
            exact (norm_sum_le _ _).trans ((Finset.sum_le_sum h).trans_eq (by simp)))"""
    return f'Theorem read_{name}. {prefix}{phrase(goal)}.\nProof. By [{reason}].\n'
out=Path('Reading')
for path in sorted(Path('../formal').glob('*.lean')):
    text=path.read_text()
    section=False
    chunks=['import '+path.stem+'\nimport Formula\n']
    for m in re.finditer(r'^(?:theorem (.*?)\s*:=|((?:open |namespace |end |omit |variable ).*?(?:\n[ \t]+[\[(].*?)*$))',text,re.S|re.M):
        if m[2]:
            chunks.append(m[2])
            if m[2].startswith(('namespace','end')): section=False
            if m[2].startswith('variable'): section=True
        else:chunks.append(render(m[1],section,text[m.end():]))
    (out/path.name).write_text('\n'.join(chunks)+'\n')
