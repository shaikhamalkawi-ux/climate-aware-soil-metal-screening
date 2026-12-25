from pathlib import Path
import zipfile,io,hashlib,json
import numpy as np,pandas as pd,shapefile
P=Path(__file__).resolve().parent
D=P/'data';D.mkdir(exist_ok=True)
ZIP=P/'raw/gemas_source.zip'
TARGETS=['CD','CO','CR','CU','FE','MN','NI','PB','ZN']
COUNTRIES=['PTG','FRA','SPA','GER','ITA']
def main():
 h=hashlib.sha256(ZIP.read_bytes()).hexdigest();assert h=='5d12bc896f2899ed405d1f41bec7a6648febb5d5ffc5de9ab9da8db14786f9b4'
 with zipfile.ZipFile(ZIP) as z:
  f=next(n for n in z.namelist() if 'Ap_Samples_AR_XRF' in n and n.endswith('.dbf'))[:-4]
  r=shapefile.Reader(shp=io.BytesIO(z.read(f+'.shp')),shx=io.BytesIO(z.read(f+'.shx')),dbf=io.BytesIO(z.read(f+'.dbf')),encoding='utf-8')
  cols=['ID','COUNTRY','TYPE_','XCOO','YCOO','XLAEA','YLAEA','ALT','SUSCEPTIBI','SUSCEPTI_1']+TARGETS
  a=[]
  for numb,sr in enumerate(r.iterShapeRecords(),1):
   rec=sr.record.as_dict();x,y=sr.shape.points[0]
   a.append({'record':numb,**{k:rec[k] for k in cols},'lon':x,'lat':y})
 df=pd.DataFrame(a)
 assert len(df)==2113
 q=df[df.COUNTRY.isin(COUNTRIES)].copy();assert len(q)==716 and q.ID.nunique()==716 and q.TYPE_.eq('Ap').all()
 q.ID=q.ID.astype(int);q=q.sort_values(['COUNTRY','ID']).reset_index(drop=True)
 mismatch=np.max(np.abs(q[['lon','lat']].to_numpy()-q[['XCOO','YCOO']].to_numpy()))
 assert mismatch<1e-7
 assert q[TARGETS].notna().all().all() and (q[TARGETS]>0).all().all()
 assert q[['SUSCEPTIBI','SUSCEPTI_1','XLAEA','YLAEA']].notna().all().all()
 q['block']=q.XLAEA.floordiv(200000).astype(int).astype(str)+'_'+q.YLAEA.floordiv(200000).astype(int).astype(str)
 q['mag1']=np.arcsinh(q.SUSCEPTIBI);q['mag2']=np.arcsinh(q.SUSCEPTI_1)
 # Unit-free common transformation, preserves signed ordering. No chemical substitutions.
 q.to_csv(D/'sites.csv',index=False)
 low={m:{'min':float(q[m].min()),'n_min':int((q[m]==q[m].min()).sum())} for m in TARGETS}
 meta={'source_sha256':h,'source_layer':f,'all_records':len(df),'selected_rows':len(q),'country_counts':q.COUNTRY.value_counts().to_dict(),'unique_ids':q.ID.nunique(),'max_geometry_coordinate_error_degrees':mismatch,'missing_targets':int(q[TARGETS].isna().sum().sum()),'nonpositive_targets':int((q[TARGETS]<=0).sum().sum()),'min_recorded_values':low,'negative_magnetic_values':{s:int((q[s]<0).sum()) for s in ['SUSCEPTIBI','SUSCEPTI_1']},'blocks':q.groupby('COUNTRY').block.nunique().to_dict(),'source_licence':'CC BY 4.0, GSI GEMAS catalogue','archive_retrieval':'exact frozen R04 nested source, GSI live endpoint HTTP 503'}
 (D/'data_audit.json').write_text(json.dumps(meta,indent=2));print(json.dumps(meta,indent=2))
if __name__=='__main__':main()
