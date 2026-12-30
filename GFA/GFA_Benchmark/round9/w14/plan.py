"""Retrospective sensitivity, after independent readings and prior to joining model outcomes."""
from pathlib import Path as P
import hashlib,json,datetime,sys
D=P('round9/w14');W=D.parent;A=P('round7');R=P('round8');B=W/'w13'
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def js(p):return json.loads(P(p).read_bytes())
flags={
 'xrd':['Yb50Mg30Cu20'],
 'published':['Ho55Al25Co20','Ce70Ga15Cu15'],
 'ten':['Ce70Ga6Cu24','Ce70Ga8Cu22','Ce70Ga10Cu20'],
 'boride':['Co63W21B16','Co56W28B16','Co65W15B20'],
 'rounding':['Mg45.5Cu36.4Yb18.2','Mg40.8Cu36.4Yb22.9','Mg36.4Cu27.3Yb36.4'],
 'ho_range':['Ho50Al35Co15','Ho50Al30Co20']}
def plan(record=False):
 p=D/'plan.json';q=D/'plan.sha256'
 if record:
    assert not p.exists()
    sources=[A/'observations.csv',A/'tables.csv',R/'protocol.json',R/'observations.csv',R/'mining/excluded.txt',P('data/bulk.csv'),P('registration.json'),P('expansion/coverage.csv'),B/'manifest.json',B/'predictions.csv',B/'rf_raw.csv',B/'series.csv',B/'phase_models.json',B/'models.json',B/'physics_inputs.csv',B/'common.py',D/'plan.py',D/'patent/input.json']+[D/x/'readings.csv'for x in ['patent','light','phases','rare']]
    assert sha(B/'manifest.json')=='a04c36d7779720b1a66864d54d80df61c2615a6fd737ae7d2c136078fe6c9b73'
    p.write_text(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='Retrospective. R8 and w13 results known, additional risks identified at secondary verification of primary sources. No changes to primary labels, selections, algorithms or thresholds.',selection='Recover 762 exclusions independently, compare all 120 readings with exact normalized compositions. Verify six PDFs and printed limits without pooling protocols or upgrading bounds. Preserve the separate control at 4 mm in Laws.',flags=flags,sensitivity='Remove each block separately and then their union, with and without removing the patent and also only the patent. If a chemistry then fails either minimum, remove entire chemistry including from fitting. Refit RF following R8 settings and full publication separation. Fixed W, H and negP. Report remaining scores on identical rods, compare H15 with H on B-Co-W. Keep individual sources and explicit omission lists. No use of method outcomes to guide selection. Additional author-conservative reading of 10 mm as a lower limit and the 14-mm failure solely at x=8 is documented separately.',hashes={a.as_posix():sha(a)for a in sources}),indent=2),encoding='utf8')
    q.write_text(sha(p),encoding='ascii')
 assert sha(p)==q.read_text()
 for f,h in js(p)['hashes'].items():assert sha(f)==h,f
if __name__=='__main__':plan('--record'in sys.argv)
