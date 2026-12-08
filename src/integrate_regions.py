"""Translate OPITeR output into direct weighted Package-X integrals.

Package-X supplies the Laurent coefficients. This driver maps the reduced
numerators and propagator powers to its one-loop integral interface.
"""
import json, hashlib, subprocess, os
import sympy as s
from sympy.parsing.mathematica import parse_mathematica
from contract_offshell_amplitudes import BASE, SOURCE, parse_scalar
from run_regions import DEST, mh, dh, dm, ds0, ds1, ds2, Q2, U, V, D

eps,mu,L=s.symbols('eps mu L')


def split_scalar(record):
    hard = record['region'] == 'Hard'
    denominators = [dh, dm] if hard else [ds0, ds1, ds2]
    basis = [Q2, U, V, *denominators]
    routes = len(record.get('routes', []))
    parts = []
    reconstructed = 0
    reduced = s.expand(parse_scalar(record['tensor_reduced']))
    for term in reduced.as_ordered_terms():
        if term == 0:
            continue
        powers = term.as_powers_dict()
        exponents = [powers.get(symbol, 0) for symbol in basis]
        assert all(int(n) == n and n >= 0 for n in exponents)
        q2, qp, qr, *weights = map(int, exponents)
        assert (routes >= 1 or qp == 0) and (routes == 2 or qr == 0)
        monomial = s.prod(symbol**n for symbol, n in zip(basis, exponents))
        coefficient = s.cancel(term/monomial)
        assert not coefficient.has(*basis)
        assert s.denom(coefficient).subs(D,4) != 0, 'Need higher epsilon order from scalar integral'
        kind = 'hard' if hard else 'soft'
        key = kind + str(routes) + '_' + '_'.join(map(str, exponents))
        parts.append(dict(key=key, kind=kind, weights=weights, q2=q2, qp=qp, qr=qr,
                          coefficient=str(coefficient)))
        reconstructed += coefficient*monomial
    assert s.cancel(reconstructed-reduced) == 0
    return parts


def main():
    source=DEST/'regions.json';data=json.loads(source.read_text())
    (DEST/'integrated.json').unlink(missing_ok=True)
    requests={};parts={}
    for r in data['records']:
        parts[r['key']]=split_scalar(r)
        for p in parts[r['key']]:requests[p['key']]={k:v for k,v in p.items() if k!='coefficient'}
    reqpath=DEST/'packagex-requests.json';reqpath.write_text(json.dumps(list(requests.values()),indent=2)+'\n')
    resultpath=DEST/'packagex-results.json';resultpath.unlink(missing_ok=True)
    process=subprocess.run([os.environ['WOLFRAMSCRIPT'],'-file',str(SOURCE/'src/packagex_integrals.wls'),str(reqpath),str(resultpath)],
                           text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (BASE/'logs/packagex-regions.log').write_text(process.stdout)
    assert process.returncode==0 and resultpath.exists(),process.stdout[-3000:]
    scalar={}
    for row in json.loads(resultpath.read_text()):
        expr=parse_mathematica(row['result']).subs({s.Symbol('Eps'):eps,s.Symbol('Mu'):mu})
        expr=expr.subs(s.log(mu**2/mh**2),-L)
        pole=s.expand(expr).coeff(eps,-1)
        finite=s.expand(expr-pole/eps)
        assert not finite.has(eps),row
        scalar[row['key']]=(pole,finite)
    assert scalar.keys()==requests.keys()
    output=[]
    for r in data['records']:
        pole=finite=s.Integer(0)
        for term in parts[r['key']]:
            coeff=parse_scalar(term['coefficient'])
            c0=s.cancel(coeff.subs(D,4));c1=s.cancel(-2*s.diff(coeff,D).subs(D,4))
            ip,iff=scalar[term['key']]
            pole+=c0*ip;finite+=c0*iff+c1*ip
        invariants={s.Symbol(k):parse_scalar(v) for k,v in r['invariants'].items()}
        pole=pole.subs(invariants,simultaneous=True)
        finite=finite.subs(invariants,simultaneous=True)
        # The three equal-mass triangle invariants may be permuted.
        finite=finite.replace(lambda expr: expr.func == s.Function('ScalarC0') and
                              len(expr.args) == 6 and len(set(expr.args[3:])) == 1,
                              lambda expr: expr.func(*sorted(expr.args[:3],key=s.default_sort_key),
                                                     *expr.args[3:]))
        output.append(dict(model=r['model'],diagram_id=r['diagram_id'],key=r['key'],region=r['region'],
                           scaleless=r['scaleless'],partition=r.get('partition'),pole=str(s.factor(pole)),finite=str(s.factor(finite)),
                           scalar_terms=parts[r['key']]))
    manifest=dict(status='INTEGRATED',regions_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  packagex_results_sha256=hashlib.sha256(resultpath.read_bytes()).hexdigest(),
                  normalization='Displayed M/h; the FeAmGen integrand is iM, and Package-X scalar results have the common i/(16pi^2) removed. Eps denotes the pole in the common MSbar convention; L=log(mh^2/mu^2).',
                  dimensional_assembly='For C(D) I, keep C(4)*I_pole/eps + C(4)*I_finite - 2*C_prime(4)*I_pole. C(D) is verified regular at D=4.',
                  distinct_scalar_integrals=len(requests),records=output)
    (DEST/'integrated.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('PACKAGE_X_INTEGRATED',len(requests),'integrals;',len(output),'diagram-region records')


if __name__=='__main__':main()
