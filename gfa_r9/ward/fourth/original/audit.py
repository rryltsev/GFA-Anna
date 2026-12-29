"""Read-only binary inspection of the supplied JAR, and reconciliation of all OQMD minima.

There is no JVM invocation, object loading or execution of supplied code.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile
import csv, hashlib, io, json, re, struct

HERE = Path(__file__).resolve().parent
W = HERE.parents[1]/'ward2018'
REF = next((W/'reference').glob('magpie-02d83afa*.zip'))
JAR = HERE/'Magpie.jar'
WEKA = HERE.parent/'runtime/weka.jar'
RAW = HERE/'oqmd_hull.txt'
SHA = lambda b: hashlib.sha256(b).hexdigest()


def write_csv(path,rows):
    with (HERE/path).open('w',encoding='utf8',newline='') as f:
        wr = csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


def phase_table():
    raw = defaultdict(list)
    lines = RAW.read_text(encoding='utf8').splitlines()
    assert lines[0].split()==['comp','energy_pa','volume_pa','magmom_pa','bandgap','delta_e','stability']
    for i,line in enumerate(lines[1:],2):
        items = line.split()
        formula = items[0]
        atoms = re.findall(r'([A-Z][a-z]?)([0-9.]+)',formula)
        assert ''.join(a+b for a,b in atoms)==formula and len(items)==7
        den = sum(Fraction(v) for _,v in atoms)
        k = tuple(sorted((e,Fraction(v)/den) for e,v in atoms))
        raw[k].append((i,float(items[5])))
    count = len(raw)
    pure = sum(len(k)==1 for k in raw)
    duplicates = sum(len(v)>1 for v in raw.values())
    with (W/'embedded/elements.csv').open(encoding='utf8') as f:
        for row in csv.DictReader(f):
            raw[((row['element'],Fraction(1)),)].append((0,0.))
    active = {}
    max_dev = 0.
    with (W/'embedded/phases.csv').open(encoding='utf8') as f:
        for row in csv.DictReader(f):
            pairs = sorted(zip(row['elements'].split('|'),map(float,row['fractions'].split('|'))))
            key = tuple((e,Fraction(v).limit_denominator(100000)) for e,v in pairs)
            max_dev = max(max_dev,*(abs(a - float(b)) for (_,a),(_,b) in zip(pairs,key)))
            assert key not in active
            active[key] = row
    assert max_dev<1.e-14 and active.keys()==raw.keys()
    # Inspect only the two double values at the prevalidated positions in the raw stream.
    with ZipFile(W/'Ward2018.zip') as z:
        binary = z.read('Ward2018/data/Dmax/Dmax-data.obj')
    assert SHA(binary)=='16b3ff24f5b2a63fd48a7918d1b1e6eb9e537ff6235c61367b1b227aa0f4481c'
    results = []
    changed = 0
    prev = 7659
    nested = 0
    for key,row in active.items():
        vals = raw[key]
        best = min(q for _,q in vals)
        offset = int(row['offset'])
        assert struct.unpack_from('>d',binary,offset)[0] == float(row['delta_e'])
        earlier = None
        if len(key)>1:
            p = binary.find(b'uq\x00~\x01*\x00\x00\x00\x06',prev,offset)
            assert p>=0
            earlier = struct.unpack_from('>d',binary,p+10+4*8)[0]
            assert earlier==vals[0][1]
            nested += 1
        prev = offset+8
        if len(key)>1 and best!=vals[0][1]:
            changed += 1
        results.append(dict(elements=row['elements'],fractions=row['fractions'],offset=row['offset'],
                            text_rows='|'.join(str(i) for i,_ in vals),
                            min_rows='|'.join(str(i) for i,v in vals if v==best),
                            nested_initial=earlier,minimum=best,embedded=row['delta_e'],delta=best-float(row['delta_e'])))
    write_csv('phases.csv',results)
    diffs = [abs(t['delta']) for t in results]
    return dict(input_rows=len(lines)-1,unique=count,unary=pure,duplicates=duplicates,
                total_after_unary=len(raw),matched=len(active),max_fraction_delta=max_dev,
                nested_matches_first=nested,nonunary_lower_than_first=changed,energy_exact=diffs.count(0.),max_energy_delta=max(diffs))


def read_class(data):
    # Java 8 ClassFile layout. Read constants, Code and LineNumberTable as data.
    src = io.BytesIO(data)
    def fmt(s):
        return struct.unpack('>'+s,src.read(struct.calcsize('>'+s)))
    def u2():
        return fmt('H')[0]
    def u4():
        return fmt('I')[0]
    assert u4()==0xcafebabe
    minor,major = fmt('HH')
    size = u2()
    pool = [None]
    while len(pool)<size:
        typ = fmt('B')[0]
        if typ==1:
            v = src.read(u2()).decode('utf8','replace')
        else:
            v = fmt({3:'i',4:'f',5:'q',6:'d',7:'H',8:'H',9:'HH',10:'HH',11:'HH',12:'HH',
                     15:'BH',16:'H',17:'HH',18:'HH',19:'H',20:'H'}[typ])
        pool.append((typ,v))
        if typ in (5,6):
            pool.append(None)
    def value(i):
        typ,v = pool[i]
        if typ==1: return v
        if typ in (3,4,5,6): return str(v[0])
        if typ in (7,8,16): return value(v[0])
        if typ==12: return value(v[0])+value(v[1])
        if typ in (9,10,11): return value(v[0])+'.'+value(v[1])
        return str(v)
    def attrs():
        return [(value(u2()),src.read(u4())) for _ in range(u2())]
    fmt('HHH')
    src.read(u2()*2)
    for _ in range(u2()):
        fmt('HHH')
        attrs()
    output = []
    for _ in range(u2()):
        flags,name,desc = fmt('HHH')
        body = dict(attrs()).get('Code')
        if not body:
            continue
        outer,src = src,io.BytesIO(body)
        fmt('HH')
        code = src.read(u4())
        src.read(8*u2())
        table = dict(attrs())['LineNumberTable']
        nums = list(struct.iter_unpack('>HH',table[2:]))
        src = outer
        for j,(start,line) in enumerate(nums):
            stop = nums[j+1][0] if j+1<len(nums) else len(code)
            # Decode only the operand references of interest, skipping variable sized payloads.
            pos = start
            tokens = []
            while pos < stop:
                op = code[pos]
                pos += 1
                n = 0
                if op in (16,18,169,188) or 21<=op<=25 or 54<=op<=58: n = 1
                elif op in (17,19,20,132,187,189,192,193,198,199) or 153<=op<=168 or 178<=op<=184: n = 2
                elif op in (185,186,200,201): n = 4
                elif op==197: n = 3
                elif op==196: n = 5 if code[pos]==132 else 3
                elif op in (170,171):
                    p = (pos+3)//4*4+4
                    if op==170:
                        low,high = struct.unpack_from('>ii',code,p)
                        n = p+8+4*(high-low+1)-pos
                    else:
                        n = p+4+8*struct.unpack_from('>i',code,p)[0]-pos
                if op in (18,19,20) or 178<=op<=185 or op in (187,189,192,193,197):
                    idx = code[pos] if op==18 else struct.unpack_from('>H',code,pos)[0]
                    tokens.append(value(idx))
                if op in (16,17):
                    tokens.append(str(int.from_bytes(code[pos:pos+n],'big',signed=True)))
                pos += n
            assert pos == stop
            output.append((value(name),line,code[start:stop].hex(),tokens))
    return major,output

def bytecode():
    checks = {
        'APEAttributeGenerator': {
            83: ('0.01','PackingThreshold'),242: ('getClosestCompositions','05b8'),
            247: ('computeDistance',),255: ('1000.0',),
            260: ('be0464b8','Math.min','StatUtils.mean'),
            339: ('1018a2',),341: ('Math.abs','989c'),
            421: ('1018a2',),423: ('0.05',),445: ('getRight','a2'),
            454: ('Math.abs','989c')},
        'GCLPCalculator': {
            51: ('0eb8','Map.put'),95: ('Map.put',),96: ('979e',),98: ('Map.put',),
            175: ('SimplexSolver',),176: ('NonNegativeConstraint','SimplexSolver.optimize'),
            184: ('1e-06','979e'),185: ('Map.put',)},
        'GCLPAttributeGenerator': {
            120: ('runGCLP',),128: ('Map.size',),139: ('getElementFraction',),
            142: ('Math.sqrt',),144: ('StatUtils.min',),145: ('StatUtils.mean',),151: ('Math.log','6b63')},
        'WekaClassifier': {120: ('AbstractClassifier.buildClassifier',),
                           133: ('AbstractClassifier.distributionForInstance',)},
        'WekaRegression': {132: ('AbstractClassifier.buildClassifier',),
                           146: ('AbstractClassifier.classifyInstance',)}
    }
    traces = []
    result = []
    with ZipFile(JAR) as jar, ZipFile(WEKA) as wk, ZipFile(REF) as source:
        assert jar.testzip() is None and wk.testzip() is None
        def names(z):
            return {s for s in z.namelist() if s.startswith('weka/') and s.endswith('.class')}
        a,b = names(jar),names(wk)
        weka_rows = []
        for path in sorted(a|b):
            left = jar.read(path) if path in a else None
            right = wk.read(path) if path in b else None
            weka_rows.append(dict(path=path,magpie_sha256=SHA(left) if left else '',
                                  runtime_sha256=SHA(right) if right else '',equal=left==right))
        write_csv('weka.csv',weka_rows)
        for name,required in checks.items():
            path, = [s for s in jar.namelist() if s.endswith('/'+name+'.class')]
            src, = [s for s in source.namelist() if s.endswith('/'+name+'.java')]
            lines = source.read(src).decode().splitlines()
            major,records = read_class(jar.read(path))
            grouped = defaultdict(list)
            for method,line,code,refs in records:
                grouped[line].append(code+' '+' '.join(refs))
            if name=='APEAttributeGenerator':
                for i in range(533,576,2):
                    m = re.fullmatch(r'return (\d+\.\d+);',lines[i-1].strip())
                    required[i] = (str(float(m.group(1))),)
            for i,terms in required.items():
                combined = ' | '.join(grouped[i])
                traces.append(dict(class_name=name,line=i,reference=lines[i-1].strip(),code_and_constants=combined,
                                   required=' | '.join(terms),matched=all(t in combined for t in terms)))
            result.append(dict(name=name,major=major,sha256=SHA(jar.read(path)),checked_lines=len(required)))
        write_csv('bytecode.csv',traces)
        return dict(weka_version=jar.read('weka/core/version.txt').decode().strip(),
                    version_runtime=wk.read('weka/core/version.txt').decode().strip(),
                    magpie_weka_classes=len(a),runtime_weka_classes=len(b),identical=sum(t['equal'] for t in weka_rows),
                    bytecode_lines=len(traces),bytecode_matching=sum(t['matched'] for t in traces),classes=result)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    files = (JAR,RAW,WEKA,REF,W/'embedded/elements.csv',W/'embedded/phases.csv')
    sums = {f.name:SHA(f.read_bytes()) for f in files}
    (HERE/'SHA256SUMS').write_text(''.join(sums[f.name]+'  '+f.name+'\n' for f in (JAR,RAW)),encoding='utf8')
    data = dict(sha256=sums,phases=phase_table(),jar=bytecode())
    (HERE/'audit.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    print(json.dumps(data,indent=2))
    p,j = data['phases'],data['jar']
    assert p['energy_exact']==p['matched']==22869
    assert j['identical']==j['magpie_weka_classes']==j['runtime_weka_classes']
    assert j['bytecode_matching']==j['bytecode_lines']
