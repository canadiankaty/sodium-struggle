"""Reproduce the descriptive comparisons in Table 3A, Figure 3 and Appendix Table A1.
Run this file with Python 3 from the extracted package. Uses the standard library only.
The directory must contain the frozen S5 crosswalk.
"""
import csv
from pathlib import Path
from collections import Counter
# Transcribed from Satterstrom et al. (2020), Figure 4E. KMT5B corresponds to SUV420H1 in the figure.
original_functions = {
    'Regulation': 'ASH1L CELF4 CHD8 DEAF1 EIF3G ELAVL3 HDLBP KDM5B KDM6B KMT2C KMT2E KMT5B LDB1 MKX NCOA1 PAX5 PHF2 PHF21A RFX3 RORB SATB1 SKI SMARCC2 TBR1 ZMYND8 ADNP ANKRD11 ARID1B ASXL3 BCL11A CHD2 CREBBP CTNNB1 DNMT3A FOXP1 FOXP2 IRF2BPL MBD5 MED13L MYT1L NACC1 NSD1 NR3C2 PHF12 POGZ PPP2R5D RAI1 SETD5 SIN3A TBL1XR1 TCF4 TCF7L2 TCF20 TLK2 TRAF7 TRIP12 VEZF1 WAC',
    'Neuronal': 'ANK2 AP2S1 CACNA2D3 DIP2A DSCAM GRIA2 KCNMA1 NRXN1 PPP1R9B PTEN SCN1A SCN2A SHANK2 SHANK3 CACNA1E GABRB2 GABRB3 GRIN2B KCNQ3 LRRC4C PRR12 SLC6A1 STXBP1 SYNGAP1',
    'Cytoskeleton': 'CORO1A DPYSL2 GFAP MAP1A PTK7 SPAST DYNC1H1 DYRK1A TAOK1',
    'Other': 'GIGYF1 GNAI1 HECTD4 KIAA0232 NUP155 PPP5C SRPRA TEK TM9SF4 TRIM23 UBR1'}
func={name:f for f,seq in original_functions.items() for name in seq.split()}
assert Counter(func.values())==dict(Regulation=58,Neuronal=24,Cytoskeleton=9,Other=11)
def group(r):
    return func[r[0].split(' / ')[-1]]
def inspect_functions(rows):
    assert len(rows)==len(func)==102
    assert {r[0].split(' / ')[-1] for r in rows}==set(func)
    labels={'Regulation':'Gene expression regulation','Neuronal':'Neuronal communication','Other':'Other','Cytoskeleton':'Cytoskeleton'}
    assert all(r[7]==labels[group(r)] for r in rows if r[5]=='1')
    for f in original_functions:
        x=[r for r in rows if group(r)==f]
        print(f,len(x),'classified',sum(int(r[5]) for r in x),'other statuses by placement',Counter(r[3] for r in x if r[5]=='0'))
    x=[r for r in rows if group(r)=='Regulation']
    assert len(x)==58 and sum(int(r[5]) for r in x)==16
    assert len([r for r in rows if group(r)!='Neuronal' and r[5]=='0'])==54

directory=Path(__file__).resolve().parent
inp=directory/'Bell_Satterstrom102_S5_Classification_Crosswalk.csv'
if not inp.exists():
    raise FileNotFoundError('Extract this script and the unmodified S5 CSV into one directory.')
with inp.open(encoding='utf-8-sig',newline='') as stream:
    header,*rows=csv.reader(stream)
assert len(rows)==len(set(r[0] for r in rows))==102
qualifying=[r for r in rows if r[5]=='1']
rest=[r for r in rows if r[5]=='0']
assert (len(qualifying),len(rest))==(42,60)
assert all(r[7]=='Outside comparison'for r in rest)
def roles(r):
    return tuple(int(x=='Yes') for x in r[8:11])
sets=[qualifying,rest]
def role_summary(group):
    counts=Counter(roles(r)for r in group)
    demand,controller,recovery=[sum(roles(r)[i]for r in group)for i in range(3)]
    return demand,controller,recovery,recovery-counts[0,0,1],counts[0,0,1],counts[0,0,0]
# Compare all functions with Figure 4E. S5 only records the function for the 42 qualifying genes.
inspect_functions(rows)
N=sum(group(r)=='Neuronal' for r in rows)
sizes=(N,len(rows)-N)
others=[r for r in rows if group(r)!='Neuronal']
nq=[r for r in others if r[5]=='0']
reg=[r for r in nq if group(r)=='Regulation']
ns=sum(r[3]=='Supporting, contextual or unresolved' for r in reg)
assert (len(others),len(nq),len(reg),ns)==(78,54,42,26)
print('Section 3.3. Regulators outside neuronal communication')
for x in [others,nq]:
    n=sum(group(r)=='Regulation' for r in x)
    print(f'{n}/{len(x)} ({100*n/len(x):.1f}%)')
print('Supporting, contextual or unresolved among those 42 regulators',ns)
ion={'Direct ion transport and excitability','Chloride persistence and inhibitory signal handling'}
def source_summary(n,neuronal):
    selected=[r for r in qualifying if (r[7]=='Neuronal communication')==neuronal]
    assert all((group(r)=='Neuronal')==neuronal for r in selected)
    assert n-len(selected)==sum((group(r)=='Neuronal')==neuronal for r in rest)
    a=sum(r[6]in ion for r in selected)
    return a,len(selected)-a,len(selected),n-len(selected)
source=[source_summary(n,i==0) for i,n in enumerate(sizes)]
assert source==[(11,7,18,6),(4,20,24,54)]
grouped=[role_summary(group)for group in sets]
assert grouped==[(21,19,32,25,7,1),(8,15,46,14,32,6)]
patterns=[(0,0,1),(0,1,1),(1,0,1),(0,1,0),(1,0,0),(1,1,1),(1,1,0),(0,0,0)]
matrix=[Counter(roles(r) for r in group) for group in sets]
if __name__=='__main__':
    print('Table 3A. Ion or inhibitory, other qualifying, all qualifying, remaining')
    for label,n,values in zip(('Neuronal communication','Other functions'),sizes,source):
        print(label,n,values)
    print('Figure 3. Demand, controller, recovery, recovery with either other role, recovery alone, none')
    for group,fig in zip(sets,grouped):
        print(len(group),fig)
    print('Exact combinations. 1 marks a strong role in S5. Roles are demand, controller, recovery.')
    for k in patterns:
        print(k,matrix[0][k],matrix[1][k])
    print('Recovery is an assigned role. These figures do not count measured recovery delays.')
