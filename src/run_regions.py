"""FORM hard/soft expansion and OPITeR handoff for Appendix A.

All amplitudes originate in the saved FeAmGen export. FORM, not this driver,
performs the Taylor expansion and product truncation. Python prepares routing
and records denominators; an independent SymPy series audits FORM's result.
"""
from collections import defaultdict
from functools import cache
import hashlib, json, re, subprocess, os
import sympy as s
from contract_offshell_amplitudes import BASE, OUT, GRAM, NLEGS, VECTORS, linear, dot, parse_scalar
from six_point import canonical_shifts, record_graphs

DEST = BASE/'results/appendix-a'
FORM = os.environ['FORM']
OPITER = str(BASE/'packages/opiter')
mh, ml, dh, dm, ds0, ds1, ds2, z = s.symbols('mh ml dh dm ds0 ds1 ds2 z')
Q2, U, V, PP, PR, R2Sq, D = s.symbols('Q2 U V PP PR R2Sq D')
LOOP = NLEGS - 1
EXTERNAL = VECTORS[:-1]
Q = (0,) * LOOP + (1,)
UNITS = [tuple(int(i == j) for i in range(NLEGS)) for j in range(LOOP)]
DOTS = r'(K[1-5]|q1)\.(K[1-5]|q1)'
GRAM_NAMES = {str(g): f'({VECTORS[i]}.{VECTORS[j]})' for (i, j), g in GRAM.items()}
GRAM_PATTERN = re.compile(r'\bG\d\d\b')
dot = cache(dot)


def form(expr):
    text = str(expr).replace('**','^')
    return GRAM_PATTERN.sub(lambda match: GRAM_NAMES[match[0]], text)


def read_form(text):
    text = re.sub(r'\s+', '', text)
    def pair(m):
        i,j=sorted([VECTORS.index(m[1]),VECTORS.index(m[2])])
        return str(GRAM[i,j])
    text = re.sub(DOTS,pair,text)
    return s.sympify(text.replace('^','**'),locals={'rat':lambda a,b:a/b},rational=True)


def canonical_soft(d, partition):
    lights = [linear(p['momentum']) for p in d['denominators'] if p['field'] == 'phi']
    numerator = parse_scalar(d['numerator_dim6'])
    if not lights:
        return numerator, [], [], []
    assert all(v[-1] in (-1, 1) for v in lights), 'Light tree propagator'
    light_vectors = [tuple(v[-1]*x for x in v) for v in lights]
    if partition:
        targets = canonical_shifts(partition)
        for pivot in light_vectors:
            for sign in (1, -1):
                shifted = {tuple(sign*(a-b) for a, b in zip(v, pivot)) for v in light_vectors}
                if shifted == set(targets):
                    oldq = tuple(-v for v in pivot[:-1]) + (sign,)
                    break
            else:
                continue
            break
        else:
            raise ValueError(f'No common loop routing for {partition}: {light_vectors}')
    else:
        oldq = tuple(-v for v in light_vectors[0][:-1]) + (lights[0][-1],)
        targets = [tuple(oldq[-1]*(a-b) for a, b in zip(v, light_vectors[0])) for v in light_vectors]

    units = [*UNITS, oldq]
    replacement = {g: dot(units[i], units[j]) for (i, j), g in GRAM.items()}
    num = s.expand(numerator.xreplace(replacement))
    props = []
    for p in d['denominators']:
        v = linear(p['momentum'])
        moved = tuple(v[i]+v[-1]*oldq[i] for i in range(LOOP)) + (v[-1]*oldq[-1],)
        if moved[-1] < 0:
            moved = tuple(-x for x in moved)
        props.append(dict(p, vector=list(map(str, moved)), square=str(dot(moved, moved))))
    lprops = [p for p in props if p['field'] == 'phi']
    assert {linear_from_record(p) for p in lprops} == {
        shift[:-1]+(1,) for shift in targets}
    return num, props, targets, list(map(str, oldq))


def linear_from_record(p):
    return tuple(map(parse_scalar,p['vector']))


def make_records(data):
    records=[]
    for m in data['models']:
        isuv=m['model']=='TwoScalarUV_UFO'
        partitions = record_graphs(m, DEST) if NLEGS == 6 else {}
        for d in m['diagrams']:
            partition = partitions.get(d['diagram_id'])
            if isuv:
                factors=[]; audit=[]
                for p in d['denominators']:
                    v=linear(p['momentum']); c=v[-1]; assert c in (-1,0,1)
                    P=v[:-1]+(0,)
                    base=dh if c and p['field']=='hh' else dm if c else -1/mh**2
                    assert c or p['field']=='hh', 'Light bridge in a retained amplitude'
                    b=2*c*dot(Q,P)
                    cc=dot(P,P)-(ml**2 if p['field']=='phi' else 0)
                    factors.append(f'Prop({form(base)},0,0,1)' if NLEGS == 6 else
                                   f'Prop({form(base)},{form(b)},{form(cc)},1)')
                    audit.append(dict(propagator_id=p['propagator_id'], base=str(base),linear=str(b),quadratic=str(cc)))
                num=parse_scalar(d['numerator_dim6'])
                records.append(dict(key=f'H{d["diagram_id"]}',model=m['model'],diagram_id=d['diagram_id'],region='Hard',
                                    input='('+form(num)+')*'+'*'.join(factors), numerator=str(num), factors=audit,
                                    scaleless=not any(p['field']=='hh' and linear(p['momentum'])[-1] for p in d['denominators'])))
            num,props,targets,shift=canonical_soft(d,partition)
            if not props:
                # All propagators are heavy. Soft expansion has no q-dependent
                # denominator; its integral is scaleless, independently of rank.
                records.append(dict(key=f'S{d["diagram_id"]}',model=m['model'],diagram_id=d['diagram_id'],region='Soft',
                                    input='0',numerator='0',factors=[],scaleless=True,routes=[],shift=[],partition=None))
                continue
            factors=[];audit=[]
            for p in props:
                if p['field']=='hh':
                    factors.append(f'SoftProp({form(parse_scalar(p["square"]))},1)')
                    audit.append(dict(p,base='heavy'))
                else:
                    name=f'ds{targets.index(linear_from_record(p)[:-1]+(0,))}'
                    factors.append(name); audit.append(dict(p,base=name))
            nh=sum(p['field']=='hh' for p in props)
            graded_num=s.Add(*(term*z**(2*nh-term.as_powers_dict().get(mh,0)) for term in s.expand(num).as_ordered_terms()))
            records.append(dict(key=('S' if isuv else 'E')+str(d['diagram_id']),model=m['model'],diagram_id=d['diagram_id'],
                                region='Soft' if isuv else 'EFT',input='('+form(graded_num)+')*'+'*'.join(factors),
                                numerator=str(num), factors=audit,
                                routes=[list(map(str, t)) for t in targets[1:]], shift=shift,
                                scaleless=False, partition=partition))
    return records


def run_form_expansion(records):
    lines=['Off Statistics;', 'Symbols mh,ml,lam0,lam1,lam2,kaph,lamh,c4,cd,c6,dh,dm,ds0,ds1,ds2,z,a,b,c,n;',
           'Vectors '+','.join(VECTORS)+';', 'CFunctions Prop,SoftProp;']
    for r in records: lines.append(f'Local {r["key"]}={r["input"]};')
    hard = 'a^n' if NLEGS == 6 else 'a^n-z*n*b*a^(n+1)+z^2*(-n*c*a^(n+1)+n*(n+1)/2*b^2*a^(n+2))'
    truncate = 'id z^n?{3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24}=0;'
    lines += [f'id Prop(a?,b?,c?,n?)={hard};', truncate, 'repeat;',
              'id once SoftProp(a?,n?)=(-1/mh^2)^n*(1+z^2*n*a/mh^2);',
              truncate, 'endrepeat;', 'id z=1;', '.sort']
    for r in records: lines.append(f'#write <expanded.txt> "{r["key"]}=%E;", {r["key"]}')
    lines.append('.end')
    path=DEST/'regions.frm';path.write_text('\n'.join(lines)+'\n')
    (DEST/'expanded.txt').unlink(missing_ok=True)
    result=subprocess.run([FORM,'-q',path.name],cwd=DEST,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True)
    (BASE/'logs/form-regions.log').write_text(result.stdout)
    values=dict(re.findall(r'([HSE]\d+)\s*=\s*(.*?);',(DEST/'expanded.txt').read_text(),re.S))
    for r in records:r['expanded']=str(s.expand(read_form(values[r['key']])))


@cache
def hard_coefficients(polynomial):
    scaling = {g:g*z**(int(i<LOOP)+int(j<LOOP)) for (i,j),g in GRAM.items()} | {ml:ml*z}
    scaled = s.expand(parse_scalar(polynomial).xreplace(scaling))
    return tuple(scaled.coeff(z, n) for n in range(3))


def audit_expansion(records, data):
    raw={(m['model'],d['diagram_id']):d for m in data['models'] for d in m['diagrams']}
    successes=[]
    for r in records:
        d=raw[r['model'],r['diagram_id']]
        if r['region']=='Hard':
            expected=parse_scalar(d['numerator_dim6'])
            for p,f in zip(d['denominators'],r['factors']):
                # Derive the scaling directly from the original polynomial,
                # separately from the vector formula used to prepare FORM.
                constant,b,c=hard_coefficients(p['polynomial'])
                assert b==parse_scalar(f['linear']) and c==parse_scalar(f['quadratic'])
                inv=parse_scalar(f['base'])
                assert (inv==dh and constant==GRAM[LOOP,LOOP]-mh**2) or (inv==dm and constant==GRAM[LOOP,LOOP]) or (inv==-1/mh**2 and constant==-mh**2)
                expected*=inv if NLEGS==6 else s.series(1/(1/inv+z*b+z**2*c),z,0,3).removeO()
            expected=s.Poly(s.expand(expected),z)
            expected=sum(expected.nth(i) for i in range(3))
        elif r['scaleless']:
            assert all(p['field']=='hh' for p in d['denominators'])
            expected=s.Integer(0)
        else:
            shift=tuple(map(parse_scalar,r['shift']))
            assert shift[-1] in (-1,1), 'Loop shift Jacobian must have modulus one'
            units=[*UNITS,shift]
            mapping={g:dot(units[i],units[j]) for (i,j),g in GRAM.items()}
            assert s.expand(parse_scalar(d['numerator_dim6']).xreplace(mapping)-parse_scalar(r['numerator']))==0
            byid={p['propagator_id']:p for p in d['denominators']}
            for p in r['factors']:
                original=byid[p['propagator_id']]
                mass=mh if p['field']=='hh' else ml
                moved=s.expand(parse_scalar(original['polynomial']).xreplace(mapping))
                assert s.expand(moved-(parse_scalar(p['square'])-mass**2))==0, 'Soft routing handoff'
            expected = parse_scalar(r['numerator'])
            if NLEGS == 6:
                # Independently use the heavy-propagator product at this order.
                heavy = [parse_scalar(p['square']) for p in r['factors'] if p['base'] == 'heavy']
                light = s.prod(s.Symbol(p['base']) for p in r['factors'] if p['base'] != 'heavy')
                expected = s.expand(expected * light * (-1/mh**2)**len(heavy)
                                    * (1+sum(heavy)/mh**2))
                expected = sum(term for term in expected.as_ordered_terms()
                               if term.as_powers_dict().get(mh,0) >= -2)
            else:
                for p in r['factors']:
                    expected*=1/(parse_scalar(p['square'])-mh**2) if p['base']=='heavy' else s.Symbol(p['base'])
                zz=s.Symbol('inverseHeavyMass')
                expected=s.series(expected.subs(mh,1/zz),zz,0,3).removeO().subs(zz,1/mh).expand()
        residual=s.factor(s.expand(expected-parse_scalar(r['expanded'])))
        assert residual==0,(r['key'],residual)
        successes.append(r['key'])
    return dict(status='PASS',checked=len(successes),keys=successes,
                method='FORM finite propagator expansion and product truncation vs independent SymPy series. Input vector decomposition also checked against original FeAmGen denominator polynomials.')


def opiter_input(expr):
    pieces=[]
    for term in s.expand(expr).as_ordered_terms():
        powers=term.as_powers_dict(); loops=[]; external=[]; residue=term; idx=0
        for i in range(LOOP):
            g=GRAM[i,LOOP]; n=powers.get(g,0);assert n.is_Integer if hasattr(n,'is_Integer') else isinstance(n,int)
            for _ in range(int(n)):
                idx+=1;loops.append(f'q1(mu{idx})');external.append(f'K{i+1}(mu{idx})')
            residue/=g**n
        coefficient=form(s.cancel(residue))
        if loops: pieces.append(f'({coefficient})*proj('+ '*'.join(external)+')*'+'*'.join(loops))
        else:pieces.append(f'({coefficient})')
    return '+'.join(pieces)


def run_opiter(records):
    lines=[f'#: IncDir {OPITER}','#include- opiter.frm','Off Statistics;',
           'Symbols mh,ml,lam0,lam1,lam2,kaph,lamh,c4,cd,c6,dh,dm,ds0,ds1,ds2;',
           'Vectors '+','.join(EXTERNAL+['R1','R2'])+';']
    for r in records:
        expr=s.Integer(0) if r['scaleless'] else parse_scalar(r['expanded'])
        ext='ext('+','.join(('R1','R2')[:len(r.get('routes',[]))])+')'
        lines.append(f'Local {r["key"]}={ext}*loop(q1)*({opiter_input(expr)});')
    # Round-trip the actual tensor INPUT, undoing only our projector packaging.
    # This checks the handoff, not OPITeR's reduction algorithm.
    roundtrip=lines+['id proj(c?)=c;','id ext(?a)=1;','id loop(?a)=1;','.sort']
    for r in records:roundtrip.append(f'#write <tensor-input-roundtrip.txt> "{r["key"]}=%E;", {r["key"]}')
    roundtrip.append('.end')
    roundpath=DEST/'tensor-input-roundtrip.frm';roundpath.write_text('\n'.join(roundtrip)+'\n')
    (DEST/'tensor-input-roundtrip.txt').unlink(missing_ok=True)
    rt=subprocess.run([FORM,'-q',roundpath.name],cwd=DEST,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True)
    (BASE/'logs/tensor-input-roundtrip.log').write_text(rt.stdout)
    values=dict(re.findall(r'([HSE]\d+)\s*=\s*(.*?);',(DEST/'tensor-input-roundtrip.txt').read_text(),re.S))
    for r in records:
        target=s.Integer(0) if r['scaleless'] else parse_scalar(r['expanded'])
        assert s.expand(read_form(values[r['key']])-target)==0,('OPITeR input conversion',r['key'])
    lines += ['#call opiter','.sort','#call symmetrise','#call leavedualtransverse','.sort',
              'id ext(?a)=1;','id loop(?a)=1;','.sort']
    for r in records: lines.append(f'#write <tensor-reduced.txt> "{r["key"]}=%E;", {r["key"]}')
    lines.append('.end')
    path=DEST/'tensor-reduction.frm';path.write_text('\n'.join(lines)+'\n')
    (DEST/'tensor-reduced.txt').unlink(missing_ok=True)
    result=subprocess.run([FORM,'-q',path.name],cwd=DEST,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True)
    (BASE/'logs/opiter-regions.log').write_text(result.stdout)
    values=dict(re.findall(r'([HSE]\d+)\s*=\s*(.*?);',(DEST/'tensor-reduced.txt').read_text(),re.S))
    for r in records:
        routes = [tuple(map(parse_scalar, v)) for v in r.get('routes', [])]
        invariants = {}
        if routes:
            invariants[PP] = dot(routes[0], routes[0])
        if len(routes) == 2:
            invariants.update({PR: dot(*routes), R2Sq: dot(routes[1], routes[1])})

        def pair(match):
            a,b=match[1],match[2]
            if a==b=='q1':
                return 'Q2'
            if 'q1' in (a,b):
                other=b if a=='q1' else a
                assert other in ('R1','R2'), ('unreduced loop tensor', r['key'], a, b)
                return 'U' if other=='R1' else 'V'
            if a.startswith('R') and b.startswith('R'):
                return ('PP' if a=='R1' else 'R2Sq') if a==b else 'PR'
            if a.startswith('R') or b.startswith('R'):
                route, other = (a,b) if a.startswith('R') else (b,a)
                return '('+str(dot(routes[int(route[-1])-1],UNITS[VECTORS.index(other)]))+')'
            i,j=sorted([VECTORS.index(a),VECTORS.index(b)])
            return str(GRAM[i,j])

        text=re.sub(r'\s+','',values[r['key']])
        text=re.sub(r'(K[1-5]|q1|R[12])\.(K[1-5]|q1|R[12])',pair,text)
        expr=s.sympify(text.replace('^','**'),locals={'rat':lambda a,b:a/b,'deno':lambda x:1/x},rational=True)
        assert not expr.atoms(s.Function), (r['key'],expr.atoms(s.Function))
        assert not any(str(x).startswith(('mu','q1','K')) for x in expr.free_symbols)
        if len(routes) == 2:
            # The six-point numerator lies in the triangle's momentum span.
            # Cancel projected Gram factors before the scalar integration.
            expr = s.cancel(expr.subs(invariants, simultaneous=True))
        r['tensor_reduced']=str(s.factor(expr))
        r['invariants'] = {str(k):str(v) for k,v in invariants.items()}


def group_six(records):
    groups = defaultdict(list)
    for record in records:
        if record['scaleless'] or record['expanded'] == '0':
            continue
        part = record.get('partition')
        if record['region'] != 'Hard':
            assert part, ('nonzero soft contribution without partition', record['key'])
        groups[(record['region'], part)].append(record)
    counts = defaultdict(int)
    reduced = []
    prefixes = {'Soft': 'S', 'EFT': 'E', 'Hard': 'H'}
    for (region, part), rows in groups.items():
        exemplar = rows[0]
        assert all(row.get('routes') == exemplar.get('routes') for row in rows)
        counts[region] += 1
        reduced.append(dict(key=prefixes[region]+str(counts[region]), region=region, partition=part,
                            model=exemplar['model'], diagram_id=None, scaleless=False,
                            diagram_ids=[row['diagram_id'] for row in rows],
                            routes=exemplar.get('routes', []),
                            expanded=str(s.expand(s.Add(*(parse_scalar(row['expanded']) for row in rows))))))
    return reduced


def main():
    DEST.mkdir(exist_ok=True)
    for f in ['regions-validation.json','integrated.json','soft-check.json']:(DEST/f).unlink(missing_ok=True)
    source=OUT/'amplitudes.json';data=json.loads(source.read_text())
    records=make_records(data)
    run_form_expansion(records)
    audit=audit_expansion(records,data)
    print('FORM_EXPANSION',audit['status'],audit['checked'],flush=True)
    if NLEGS == 6:
        records = group_six(records)
    run_opiter(records)
    manifest=dict(status='GENERATED',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),records=records)
    (DEST/'regions.json').write_text(json.dumps(manifest,indent=2)+'\n')
    audit['regions_sha256']=hashlib.sha256((DEST/'regions.json').read_bytes()).hexdigest()
    audit['tensor_input_roundtrip']='PASS: all tensor inputs contract back to the original scalar-product numerators before calling OPITeR.'
    (DEST/'regions-validation.json').write_text(json.dumps(audit,indent=2)+'\n')
    print('OPITER_HANDOFF_COMPLETE',len(records),flush=True)


if __name__=='__main__':main()
