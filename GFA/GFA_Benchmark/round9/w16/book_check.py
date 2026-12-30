"""Read-only OOXML cross-check. Does not change the workbook or require Excel."""
from . import prepare
from .results import *
from zipfile import ZipFile
from xml.etree.ElementTree import fromstring
def main():
    d=prepare.main()
    with ZipFile(prepare.destination)as f:
        assert f.testzip() is None
        wb=fromstring(f.read('xl/workbook.xml'))
        names=['Итог','Системы','Варианты','Интервалы','Фазы','Статьи','Dmax','Резерв','Отбор']
        assert [t.get('name')for t in wb.findall('.//{*}sheet')]==names
        assert all(x.get('activeTab','0')=='0'for x in wb.findall('.//{*}workbookView'))
        strings=[''.join(y.text or '' for y in x.iter('{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t'))for x in fromstring(f.read('xl/sharedStrings.xml'))]
        def val(el):
            t=el.get('t');v=el.findtext('{*}v')
            if t=='s':return strings[int(v)]
            if t=='inlineStr':return ''.join(el.find('{*}is').itertext())
            if t=='e':raise AssertionError(el.attrib)
            if t=='str':return v
            return float(v) if v else None
        expected=['','systems','cases','interval','phase','articles','obs','reserve','groups']
        links=0;fx=0;count=0
        tables=[fromstring(f.read(name))for name in f.namelist()if re.fullmatch(r'xl/tables/table\d+\.xml',name)]
        assert len(tables)==8 and all(k.find('{*}autoFilter').get('ref')==k.get('ref')for k in tables)
        style=fromstring(f.read('xl/styles.xml'));fonts=style.find('{*}fonts');xf=style.find('{*}cellXfs')
        for i,key in enumerate(expected,1):
            doc=fromstring(f.read(f'xl/worksheets/sheet{i}.xml'))
            tags=[x.tag.split('}')[-1]for x in doc]
            order=['sheetPr','dimension','sheetViews','sheetFormatPr','cols','sheetData','autoFilter','mergeCells','conditionalFormatting','dataValidations','hyperlinks','printOptions','pageMargins','pageSetup','drawing','tableParts']
            assert [v for v in tags if v in order]==[v for v in order if v in tags]
            pane=doc.findall('.//{*}pane')
            if i==1:assert not pane
            else:
                assert len(pane)==1 and pane[0].get('ySplit')=='1'
                assert int(pane[0].get('xSplit'))==(2 if i in (4,7,8,9)else 1)
            cells={e.get('r'):e for e in doc.findall('.//{*}c')}
            obs={a:val(v)for a,v in cells.items()}
            for a,el in cells.items():
                if el.find('{*}f')is not None:
                    assert obs[a]is not None
                    fx+=1
                if obs[a] is None:continue
                index=int(el.get('s','0'));font=fonts[int(xf[index].get('fontId','0'))]
                assert font.find('{*}name').get('val')=='Helvetica Neue'
                assert float(font.find('{*}sz').get('val'))==(14 if i==1 and a=='B2'else 10),(i,a,font.find('{*}sz').get('val'))
            if i==1:
                assert abs(float(doc.find('{*}cols')[0].get('width'))-2)<0.15
                totals=dict(C8=9,D8=7,E8=120,F8=641,H8=6,C9=8,D9=6,E9=104,F9=602,H9=7,C23=1,D23=17,E23=82,F23=39/82,G23=38/82,H23=-1/82,C29=86,D29=13,E29=37,F29=36,G29=57,H29=0,C30=86,E30=7,G30=57)
                for k in range(4):
                    for l,case,col in [('C',0,5),('D',0,9),('E',1,5),('F',1,9)]:
                        totals[l+str(14+k)]=d['cases'][case][col+k]
                for a,v in totals.items():assert abs(obs[a]-v)<1e-10 and cells[a].find('{*}f')is not None,a
                continue
            arr=d[key];header=[obs[chr(65+k)+'1']for k in range(len(arr[0]))]
            assert any([c.get('name')for c in t.find('{*}tableColumns')]==header and t.get('ref')==f'A1:{chr(64+len(header))}{len(arr)+1}'for t in tables)
            for line,record in enumerate(arr,2):
                for j,v in enumerate(record):
                    a=chr(65+j)+str(line);u=obs.get(a)
                    if isinstance(v,dict):
                        assert cells[a].findtext('{*}f')=='HYPERLINK("'+v['url']+'","'+v['label']+'")'
                        assert u==v['label'];links+=1
                    elif isinstance(v,(int,float)):assert abs(u-v)<1e-9,(key,a,u,v)
                    else:assert (u or None)==(v or None),(key,a,u,v)
                count+=1
        assert links==310
        print('OOXML verified',len(names),'tabs,',len(tables),'filters,',count,'rows,',fx,'formulas including',links,'links with saved targets.')
if __name__=='__main__':main()
