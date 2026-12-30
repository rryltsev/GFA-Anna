"""Manual patent status appendix, linked to the specific downloaded files."""
from survey import *
def review():
    info=[
      ('CN106676432A','PS_CN106676432A.html','Abstract, §§0026,0033, Figs.1–4','Fe70.4C7.1Si3.3B5.5P8.7Mo2.5Al2Ga0.5, 7 mm. Fe69.4 + S1 replaces Fe1, 8 mm composite. 8/9 elements.'),
      ('CN106906432B','LiPatentB.html','Abstract, §0016','Co71Mo9P14B6, 4.5 mm J-quenched rod, quaternary.'),
      ('CN106906432A','LiPatent.html','Abstract','Same composition, family as B.'),
      ('CN109457166B','PS_CN109457166B.html','Abstract, §§0035,0042–0045','Fe71−xRExNb6B23 with x=1–7, RE=Gd/Tb/Dy/Ho/Er/Tm. All quaternary.'),
      ('CN109457166A','PS_CN109457166A.html','Abstract','Same formula and family as B.'),
      ('DE2861328D1','PS_DE2861328D1.html','Family EP0002923B1','See European grant, ribbons.'),
      ('EP0002923B1','EP0002923B1.pdf','p.4 Examples, pp.5–7 Tables I–IV','Ni-W-B and other ternaries, 25.4–30.5 µm ribbons on rotating substrate.'),
      ('US4210443A','US4210443.pdf','p.1 priority identification, p.3 col.4 Examples','Common US priority, narrower claim. Ribbons.'),
      ('US4152147A','US4152147A.pdf','p.4 col.4 Examples, Table I','Fe82−xB18Bex, x=2,4,6,8,10. 35–50 µm ribbons.'),
      ('US4221592A','US4221592A.pdf','p.4 col.5 Examples and col.6 Table II','Iron group and B. Continuous ribbons, also binary and ternary, thickness 0.001–0.003 inch.'),
      ('WO2003085151A1','WO2003085151A1.html','Abstract','Co-(Fe)-B-Si-M, M ≥3 at.%, at least four elements even if Fe=0.'),
      ('JP3713265B2','JP3713265B2.html','Abstract','(Co1−nTn)100−y−wMyBw, T=Fe/Ni, M=Ta/Hf/V/W, n>0 and y>0.'),
      ('CN120311116A','CN120311116A.html','Abstract, §0088','Co-Fe-Nb8-B-Si2-Mo, still four elements in example 3 without Mo and Fe.'),
      ('CN1403615A','CN1403615A.pdf','pp.8–10 Examples, Table 2','No.1 Fe balance/Sn2.55/B5.11 wt.% ribbon 25–50 µm. Rods nos.3,5,10 are multinary.'),
    ]
    extra={
      'CN100432269C':'Fe-Sn-P-C-B-Si-M1-M2. Same as CN1528938A.',
      'CN100457955C':'§0030 Fe-Ni-Cr-Mo-Y-C-B.',
      'CN101487106B':'§0016 (Fe72Mo4B24)96Tb4, rod diameter 2–3 mm.',
      'CN102758151B':'Fe-M-Cr-Mo-B-C-Si-P, positive minimum of Si, P, C, B and Cr.',
      'CN103014566A':'§0023 Fe-Co-Cr-Mo-C-B-Y.',
      'CN103060724B':'§0036 Fe55Co10Ni5Mo5P10C10B5.',
      'CN103348032A':'Table 1 Fe80P12.5C5B2.5 variants with Mo, Ni, Cr and Si. No qualifying new ternary verified.',
      'CN103757450A':'§0016 (Fe90Co10)82P6C7B3Si2.',
      'CN103805921B':'§0020 Nominal Fe80P13C7 (masked), actual Fe79.4Si1P12.8C6.8.',
      'CN104233120A':'§0022 Fe72B20Y4Nb4−xTix, x=1–4.',
      'CN108504965A':'§0028 Fe48−xCoxCr15Mo14C7B14Tm2.',
      'CN109930086A':'Fe65Cr10Mo5P13C7.',
      'CN117758171A':'Mo-Co-Cr-B-C all elements mandatory.',
      'CN120866747A':'Ni40Zr28.5Ti16.5Al10Cu5−xSix, x=0–2.',
      'CN1528938A':'Fe-Sn-P-C-B-Si-M1-M2. See CN100432269C.',
      'CN1514035A':'§0037 Fe61Co7Zr9.5Mo5W2B15.5.',
      'JP2005290468A':'Ribbon production.',
      'JP2011231351A':'Co-Fe-B-Si-Mo at minimum.',
      'KR100723167B1':'Fe-Ni-(Zr)-Si-B + misch metal, strip casting.',
      'KR100838732B1':'Fe-Cr-Mo-Si-Nb-C-B-P.'
    }
    assert {x.stem[4:] for x in P('.').glob('new_*.html')}==set(extra)|{'US4152147A','US4221592A','CN1403615A'}
    info.extend((key,'new_'+key+'.html','Abstract or indicated example',v)for key,v in extra.items())
    assert {z['publication'] for z in rows('../../w08/cross/next.csv')if z['route']=='Fe/Co'}=={z[0] for z in info[:6] if z[0] not in {'CN109457166A','CN106906432A'}}
    final=[]
    for patent,f,loc,reason in info:
        meta=load(f+'.meta.json')
        final.append((patent,f,loc,reason,meta['source'],'https://patents.google.com/patent/'+patent+'/en'))
    save('screen.csv','publication,asset,locator,status,asset_url,patent_url',final)
    print(len(final),'patent publications in supplementary and targeted review')
if __name__=='__main__':review()
