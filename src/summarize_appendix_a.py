"""Integrated UV-soft/EFT verification and per-topology Appendix-A results."""
import hashlib,json
from collections import Counter, defaultdict
import sympy as s
from contract_offshell_amplitudes import BASE,GRAM,NLEGS,parse_scalar
from run_regions import DEST

lam0,lam1,lam2,kaph,c4,cd,c6=s.symbols('lam0 lam1 lam2 kaph c4 cd c6')
ss,tt,uu,v1,v2,v3=s.symbols('s t u v1 v2 v3')
invariants={GRAM[0,0]:v1,GRAM[1,1]:v2,GRAM[2,2]:v3,
            GRAM[0,1]:(ss-v1-v2)/2,GRAM[0,2]:(v1+v3-tt)/2,GRAM[1,2]:(v2+v3-uu)/2}


def simplify(expr):
    if NLEGS == 4:
        return s.factor(s.together(s.expand(expr.subs(invariants,simultaneous=True))))
    # Each one-loop term is linear in scalar integrals and scale logarithms.
    # Factor the coefficients independently to avoid a large joint polynomial.
    coefficients = defaultdict(list)
    for term in s.expand(expr).as_ordered_terms():
        kernel = s.prod(x for x in term.args if x.is_Function) if term.is_Mul else (
            term if term.is_Function else s.Integer(1))
        coefficients[kernel].append(term/kernel)
    return s.Add(*(kernel*s.factor(s.Add(*terms)) for kernel,terms in coefficients.items()))


def main():
    path=DEST/'integrated.json';data=json.loads(path.read_text())
    (DEST/'soft-check.json').unlink(missing_ok=True)
    groups=json.loads((BASE/'results/classification.json').read_text()) if NLEGS==4 else {}
    totals={};classes={}
    for theory,region in [('UV','Soft'),('UV','Hard'),('EFT','EFT')]:
        rows=[row for row in data['records'] if row['region']==region]
        totals[theory+region]={part:simplify(sum(parse_scalar(row[part]) for row in rows)) for part in ['pole','finite']}
        model='TwoScalarUV_UFO' if theory=='UV' else 'ScalarGreenEFT_UFO'
        for group in groups.get(model, {}).get('classes', []):
            selected=[row for row in rows if row['diagram_id'] in group['diagram_ids']]
            classes[group['id']+region]=dict(count=len(selected),diagram_ids=group['diagram_ids'],
                **{part:str(simplify(sum(parse_scalar(row[part]) for row in selected))) for part in ['pole','finite']})
    tree={c4:lam0-3*lam1**2,cd:4*lam1**2,c6:45*lam1**2*lam2-15*lam1**3*kaph}
    partitions = 0
    if NLEGS == 6:
        def by_partition(region):
            return {tuple(map(tuple, row['partition'])): row for row in data['records']
                    if row['region'] == region}

        uv = by_partition('Soft')
        eft = by_partition('EFT')
        assert uv.keys() == eft.keys()
        assert Counter(map(len, eft)) == {2: 15, 3: 15}
        for part in eft:
            for term in ['pole','finite']:
                difference = s.expand(parse_scalar(uv[part][term]) - parse_scalar(eft[part][term]).subs(tree))
                assert difference == 0, ('UV soft != EFT loop', part, term, difference)
        partitions = len(eft)
    residuals={}
    for part in ['pole','finite']:
        difference=simplify(totals['UVSoft'][part]-totals['EFTEFT'][part].subs(tree))
        assert difference==0,('UV soft != EFT loop',part,difference)
        residuals[part]=str(difference)
    report=dict(status='PASS',integrated_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                residuals=residuals,scope='Integrated FORM -> OPITeR -> Package-X UV soft sum equals EFT loop sum off shell through dimension six, including poles and finite parts.')
    (DEST/'soft-check.json').write_text(json.dumps(report,indent=2)+'\n')
    hard=totals['UVHard']['finite']
    summary=dict(normalization='Every displayed amplitude is M/h; poles are the coefficients of 1/eps.',
                 totals={key:{part:str(value) for part,value in values.items()} for key,values in totals.items()},
                 classes=classes, partitions=partitions)
    if NLEGS == 4:
        assert all(s.diff(hard,v)==0 for v in [v1,v2,v3])
        assert s.simplify(s.diff(hard,ss)-s.diff(hard,tt))==s.simplify(s.diff(hard,ss)-s.diff(hard,uu))==0
    else:
        assert not hard.has(*GRAM.values())
    (DEST/'amplitude-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('INTEGRATED_SOFT_CHECK',residuals,'partitions',partitions)
    print('HARD_POLE',totals['UVHard']['pole'])
    print('HARD_FINITE',hard)


if __name__=='__main__':main()
