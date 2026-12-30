from round9.w14.plan import *
def amend(record=False):
    plan();d=D/'amend.json';q=d.with_suffix('.sha256')
    more=['Ho52.5Al32.5Co15','Ho52.5Al30Co17.5','Ho52.5Al27.5Co20','Ho52.5Al25Co22.5']
    source=next(P('round3/light').glob('Ho*bulk*.pdf'))
    x=dict(reason='Before all w14 RF fits. The planned two-point Ho deletion covers Ho=50. Section 2 says 55 to 65 at.% Ho and therefore also leaves out all four markers at Ho=52.5. Retain the two-point scenario, add the full six and both union cases. Keep all six in the primary benchmark based on Fig.1 and section 3.',extra=more,scheme='One fit per case, seed and test chemistry. Include all and no-patent to verify two historical reference forecasts; 6 original main blocks, original union and union without patent; extra 6-Ho deletion, amended union and amended union without patent. Remove the full chemistry after case filtering if fewer than 5 direct or 3 unequal pairs.',sha256={f.as_posix():sha(f) for f in [source,D/'amend.py',D/'plan.json',D/'light/S17_T3.png',D/'light/S17_f4b.png',D/'rare/Ho_F1.png']})
    if record:
        assert not d.exists()
        d.write_text(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),**x),indent=2,ensure_ascii=False),encoding='utf8');q.write_text(sha(d),encoding='ascii')
    data=js(d);del data['utc'];assert data==x and q.read_text()==sha(d)
    return more
if __name__=='__main__':amend('--record'in sys.argv)
