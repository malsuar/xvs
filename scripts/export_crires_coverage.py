"""Extract actual detector intervals through the PDF's structured tables."""
import argparse
import hashlib
import json
from pathlib import Path
import pdfplumber


URL='https://www.eso.org/sci/facilities/paranal/instruments/crires/doc/CRIRES_User_Manual_P116.1.pdf'


def main():
    parser=argparse.ArgumentParser();parser.add_argument('manual',type=Path);args=parser.parse_args()
    root=Path(__file__).resolve().parents[1];settings={}
    with pdfplumber.open(args.manual) as pdf:
        for pi in [90,91]:
            for table in pdf.pages[pi].extract_tables():
                for row in table:
                    if not row[0]:continue
                    name=row[0].splitlines()[0]
                    if name not in ['H1567','K2148']:continue
                    columns=[s.splitlines() for s in row[1:5]]
                    if len(set(map(len,columns)))!=1:raise ValueError('table columns not aligned')
                    intervals=[]
                    for index,order in enumerate(columns[-1]):
                        if '*' in order:continue
                        for detector in range(3):
                            entry=columns[detector][index]
                            if '*' in entry:continue
                            lo,hi=map(float,entry.split(' - '))
                            intervals.append(dict(order=int(order),detector=detector+1,lower_nm=lo,upper_nm=hi))
                    settings[name]=dict(manual_page=pi+1,intervals=intervals)
    if set(settings)!={'H1567','K2148'}:raise ValueError('requested settings absent')
    report=dict(source=URL,document='ESO-254264 P116.1, Table20; also valid P117/P118 per ESO documentation index',
        manual_sha256=hashlib.sha256(args.manual.read_bytes()).hexdigest(),
        vignetted_orders_excluded=True,settings=settings)
    target=root/'data/screening';target.mkdir(exist_ok=True)
    (target/'crires_coverage.json').write_text(json.dumps(report,indent=2)+'\n')
    print({k:len(v['intervals']) for k,v in settings.items()})


if __name__=='__main__':main()
