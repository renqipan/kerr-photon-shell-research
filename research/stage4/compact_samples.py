"""Retain one diagnostic connected ray per 512-point batch and polar sign.

All scramble area estimates and total hit counts are retained separately;
the complete point sets are reproducible from the published Sobol seeds.
"""
from pathlib import Path
import csv
ROOT=Path(__file__).resolve().parent/'results'


def main():
    for path in sorted(ROOT.glob('connected*csv')):
        out=path.with_suffix('.partial');seen=set();count=0
        with path.open() as src,out.open('w',newline='') as dst:
            rd=csv.DictReader(src);wr=csv.DictWriter(dst,fieldnames=rd.fieldnames,lineterminator='\n');wr.writeheader()
            for row in rd:
                key=(row['inclination_deg'],row['power'],row['seed'],int(row['index'])//512,row['sign'])
                if key in seen:continue
                seen.add(key);wr.writerow(row);count+=1
        out.replace(path);print(path.name,count,flush=True)


if __name__=='__main__':main()
