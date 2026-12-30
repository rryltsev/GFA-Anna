"""Usage: python trajectory_check.py native_converted.csv --p0 1 --blocks 10
One file per production window. energy columns in eV for the whole cell, volume in A^3 and pressure in bar.
Data must be equally spaced. Block SEM is diagnostic: inspect stationarity and correlation separately."""
import argparse,math,numpy as np,pandas as pd
def check(df,p0,blocks):
 required=['step','N','T_K','pe_eV','ke_eV','P_bar','V_A3']
 if df[required].isna().any().any() or not np.isfinite(df[required].to_numpy()).all():raise ValueError('Nonfinite value')
 n=df.N.iloc[0]
 if n<=0 or int(n)!=n or df.N.nunique()!=1 or min(df.V_A3)<=0 or min(df.T_K)<=0:raise ValueError('Invalid N, V or T')
 if len(df)<blocks*2 or blocks<2 or df.step.diff().dropna().nunique()!=1 or min(df.step.diff().dropna())<=0:raise ValueError('Check steps, blocks and production range')
 conv=96.485332123/n;pv=6.02214076e-5/n
 z=pd.DataFrame({'T':df.T_K,'p':df.P_bar,'V_molar_cm3':.602214076*df.V_A3/n,'U_pot':conv*df.pe_eV,'K':conv*df.ke_eV,'p0V':pv*p0*df.V_A3,'pV':pv*df.P_bar*df.V_A3})
 z['H_at_p0']=z.U_pot+z.K+z.p0V
 z['H_thermo']=z.U_pot+z.K+z.pV
 if 'H_code_eV' in df:z['residual_code']=(df.H_code_eV*conv-z.H_thermo)
 size=len(z)//blocks; used=blocks*size; B=z.iloc[:used].groupby(np.arange(used)//size).mean()
 tab=pd.DataFrame({'mean':z.mean(),'first_half':z.iloc[:len(z)//2].mean(),'last_half':z.iloc[len(z)//2:].mean(),'SEM_blocks':B.std(ddof=1)/math.sqrt(blocks)})
 return tab,B,len(z)-used
if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('csv');a.add_argument('--p0',type=float,default=1.0);a.add_argument('--blocks',type=int,default=10)
 v=a.parse_args();t,b,r=check(pd.read_csv(v.csv),v.p0,v.blocks);t.to_csv(v.csv+'.check.csv');b.to_csv(v.csv+'.blocks.csv')
 print(t.to_string());print('Tail frames omitted in SEM only:',r)
