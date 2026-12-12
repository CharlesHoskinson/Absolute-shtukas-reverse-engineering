from logs import *
ids=[1,5,6,9,11,12,13]
for m in ids:
    field=(tmp/'fields'/f'{m}.out').read_text().splitlines()[0].split(' ',2)[2]
    t=(tmp/f'{m}.fast').read_text().splitlines()[-1]
    assert t.startswith('certificate '+str(m)+' ')
    print(f'check({m},{field},'+t.split(' ',2)[2]+')')
