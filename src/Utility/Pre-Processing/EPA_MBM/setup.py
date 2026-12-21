#!/usr/bin/env python3
#written by Zhengui Wang on 9/20/2022
#Note: This script is still under development/testing, and is for VIMS SCHISM use only.
#      When the development is done, we will make it public at approperiate time.
from pylib import *
import subprocess as sbp
from shutil import copyfile,copy2
p=zdata(); p.flag={}

#----------------------------------------------------------------------
#Inputs:
#  base:  reference run for current setup
#  flag=0:
#       if base is not None:  create link to the input file in base run
#       if base is None: skip this file
#  flag=1: re-generate input file
#----------------------------------------------------------------------
p.StartT=datenum(1991,1,1);  p.EndT=datenum(2000,12,31) #simulation time

p.base= 'None' # reference run
p.grid_dir='/sciclone/data10/wangzg/CBP/grid/v9d' #directory of hgrid & vgrid; p.grid_dir=p.base if it is None

#models
p.flag['ICM']= 0  #ICM   model (1: 21 variables; 10: 21-variable offline mode; 2: 17 variables; 20: 17-variable offline mode)
p.flag['SED']= 0  #SED3D model
p.flag['WWM']= 0  #Wave  model

#sub-modules
p.flag['VEG'] = 0 #Hydro Vegetation module
p.flag['CLAM']= 0 #ICM: oyster/clam model
p.flag['SAV'] = 0 #ICM: SAV model
p.flag['WET'] = 0 #ICM: tidal-wetland model

#model inputs
p.flag['elev2D.th.nc']         = 0 #hydro
p.flag['TEM_3D.th.nc']         = 0 #hydro
p.flag['TEM_nu.nc']            = 0 #hydro
p.flag['SAL_3D.th.nc']         = 0 #hydro
p.flag['SAL_nu.nc']            = 0 #hydro
p.flag['uv3D.th.nc']           = 0 #hydro
p.flag['sflux']                = 0 #hydro
p.flag['albedo.gr3']           = 0 #hydro
p.flag['watertype.gr3']        = 0 #hydro (1: max=8; 2: max=7)
p.flag['diffmin.gr3']          = 0 #hydro
p.flag['diffmax.gr3']          = 0 #hydro
p.flag['shapiro.gr3']          = 0 #hydro
p.flag['soil_*.gr3']           = 0 #hydro
p.flag['tvd.prop']             = 0 #hydro
p.flag['windrot_geo2proj.gr3'] = 0 #hydro
p.flag['veg_*.gr3']            = 0 #hydro: veg module (SAV drag effect)
p.flag['rough.gr3']            = 0 #hydro,SED
p.flag['bctides.in']           = 0 #hydro,SED,ICM
p.flag['hotstart.nc']          = 0 #hydro,SED,ICM
p.flag['source.nc']            = 0 #hydro,SED,ICM
p.flag['ICM_3D.th.nc']         = 0 #ICM (1: WOA data; 2: NEFSC data)
p.flag['ICM_nu.nc']            = 0 #ICM (1: nudging at ocean bnd; 2: nuding near bay mouth)
p.flag['ICM_sflux.th.nc']      = 0 #ICM
p.flag['ICM_param.nc']         = 0 #ICM
p.flag['SED_hvar_*.ic']        = 0 #SED
p.flag['bed_frac_*.ic']        = 0 #SED
p.flag['bedthick.ic']          = 0 #SED
p.flag['hgrid_WWM.gr3']        = 0 #WWM
p.flag['wwmbnd.gr3']           = 0 #WWM

#uncomment to update lastest format of param files from SCHISM, to be consistent with the executable
p.schism='/sciclone/data10/wangzg/schism'  #SCHISM repository

#databases
p.bdir='/sciclone/data10/wangzg/CBP/database/'         #MBM database dir
p.MBM_init  = p.bdir+'MBM_init.npz'                    #MBM database: multiple datasets
p.source    = p.bdir+'load_p7_v9.npz'                  #CBP watershed sources
p.atmdep    = p.bdir+'atm_p7_v1.npz'                   #CBP atmospheric deposition
p.hycom     = p.bdir+'hycom_dist.nc'                   #HYCOM database
p.sflux     = p.bdir+'sflux_ERA5'                      #sflux database
p.WW3       = p.bdir+'WW3'                             #WW3 wave forcing
p.hydro_out = p.bdir+'hydro/RUN17/outputs'             #hydro_out for offline ICM model
p.region    = p.bdir+'region/'                         #region files
p.outdir    = '/sciclone/scr30/{}/CBP'.format(os.environ['USER']) #parental direcotry of outputs
p.dt_offline= 1800 #sec: time step for offline ICM mode

#----------------------------------------------------------------------
#model configuration (***no change beyond here***)
#----------------------------------------------------------------------
#pre-proc: read grid, and define alias functions
if p.base=='None': p.base=None
if p.grid_dir=='None': p.grid_dir=None
M=read(p.MBM_init,1) #MBM database
M.f2=M.gd.interp #2D interpolator
M.f3=lambda x: interp_schism_3d(M.gd,M.vd,x.T,(gd,vd))  #3D interpolator
def add_var(Z,svar,dim,data): v=zdata(); v.dimname=dim; v.val=data; Z.attr(svar,v)  #define fun to add variables
relpath=lambda x: os.path.relpath(os.path.realpath(x))
def pattr(x,a): p.flag[x]=a

#check reference run, and reset grid_dir
if (p.base is not None) and (not fexist(p.base)): sys.exit('reference run not exist: {}'.format(p.base))
if p.grid_dir is None: p.grid_dir=p.base
ficm=['ICM_3D.th.nc','ICM_nu.nc','ICM_sflux.th.nc','ICM_param.nc','CLAM','SAV','WET']
fsed=['SED_hvar_*.ic','bed_frac_*.ic','bedthick.ic','SED_nudge.gr3']; fwwm=['hgrid_WWM.gr3','wwmbnd.gr3']; p.flag['SED_nudge.gr3']=0
[pattr(i,0) for i in ficm if p.flag['ICM']==0]; [pattr(i,0) for i in fsed if p.flag['SED']==0]; [pattr(i,0) for i in fwwm if p.flag['WWM']==0]

#link or remove files
for fname in p.flag:
    if ((fname in ficm) and p.flag['ICM']==0) or ((fname in fsed) and p.flag['SED']==0) or ((fname in fwwm) and p.flag['WWM']==0): continue
    sn='{}/{}'.format(p.base,fname); sns=glob(sn) if ('*' in fname) else [sn,]; fns=[os.path.basename(i) for i in sns]
    if fname.endswith('_nu.nc'): sns.append(sn[:-6]+'_nudge.gr3'); fns.append(fname[:3]+'_nudge.gr3') #nudge.gr3
    [os.symlink(relpath(s),f) for s, f in zip(sns,fns) if (p.base is not None) and p.flag[fname]==0 and fexist(s) and not fexist(f)]
    if p.flag[fname]==1 and fexist(fname): os.remove(fname) if os.path.isfile(fname) else os.system('rm -rf {}'.format(fname)) #remove file
if p.base is not None: [copy2(i,os.path.basename(i)) for i in r_[glob(p.base+'/run.schism'),glob(p.base+'/pschism_*')]]

#add hydro output for ICM offline mode; add istation.in
if p.flag['ICM'] in [10,20]: fn='hydro_out'; [os.remove(fn) if fexist(fn) else '']; os.symlink(p.hydro_out,fn)
if p.flag['ICM']!=0: schism_bpfile(*M.station_xyz.T,M.station_name).save('istation.in')

#create outputs directory
if not fexist('outputs'):
   outdir='{}/{}/outputs'.format(p.outdir,os.path.basename(os.path.abspath('.'))); os.symlink(outdir,'outputs')
   if not fexist(outdir): os.system('mkdir -p {}'.format(outdir))
   if not fexist('outputs'): sys.exit('check p.outdir path: {}'.format(outdir))

#hgrid.gr3, hgrid.ll, vgrid.in, grid.npz
p.grd='grid.npz'
for fname in ['hgrid.gr3','hgrid.ll','vgrid.in','grid.npz']:
    print('writing '+fname)
    sname=relpath('{}/{}'.format(p.grid_dir,fname))
    if not fexist(sname): sys.exit('{}/{} not exist'.format(p.grid_dir,fname))
    if os.path.islink(fname) or (fexist(fname) and sname!=fname): os.remove(fname)
    if sname!=fname: os.symlink(sname,fname)
gd,vd=grd(p.grd,fmt=2) #read grid

#----------------------------------------------------------------------
#parameter files
#----------------------------------------------------------------------
#copy parameter files
fnames=['param.nml','sediment.nml','wwminput.nml','icm.nml']
modules=['hydro','SED','WWM','ICM']; p.flag['hydro']=1
for fname,module in zip(fnames,modules):
    if fexist(fname) or p.flag[module]==0: continue
    sname='{}/{}'.format(p.base,fname); pname=p.bdir+'param/'+fname
    if fexist(sname):
       copyfile(sname,fname); print('copy {} from {}'.format(fname,p.base))
    else:
       copyfile(pname,fname); print('writing {}'.format(fname))
    if hasattr(p,'schism') and module!='WWM':
       pn0='old_'+fname; pn=p.schism+'/sample_inputs/'+fname; os.rename(fname,pn0); copyfile(pn,fname); P=read(pn0); S=read(pn)
       [chparam(fname,i) for i in S if ((i not in P) and fname=='param.nml' and (not i.startswith('iof_')))] #remove new parameters
       chparam(fname,source=pn0); os.remove(pn0) #update parameter values
       if p.flag['SED']==1 and fname=='param.nml': #add sediment output channel
          P=read(fname,1); nsed=max([i for i in arange(23) if 'iof_sed({})'.format(i) in P])
          for i in arange(nsed+1,28):
              if 'iof_sed({})'.format(i) in P: continue
              chparam(fname,'iof_sed({})'.format(i-1),'1\n   iof_sed({}) = 1'.format(i))

#change parameter values in [param.nml, wwminput.nml,icm.nml]
fname='param.nml'; sname='{}/{}'.format(p.base,fname); pm={}; pm['ihot']=1; pm['iveg']=p.flag['VEG'] #reset ihot=1
if not fexist(sname):
   if p.flag['SED']==1: pm['inu_tr(5)']=1; pm['nspool']=12; pm['iof_sed(27)']=1
   if p.flag['WWM']==1: pm['ics']=2; pm['nspool']=12; pm['icou_elfe_wwm']=1; pm['iwbl']=2
   if p.flag['ICM_nu.nc']==1: pm['inu_tr(7)']=2; pm['vnf1']=0.01
   if p.flag['SED']==1 and p.flag['WWM']==1: #for offline transport mode
      for i in [13,21,27,29,30]:  pm['iof_hydro({})'.format(i)]=1
   s=num2date(p.StartT); pm['start_year']=s.year; pm['start_month']=s.month; pm['start_day']=s.day; pm['rnday']=int(p.EndT-p.StartT-1)
if p.flag['ICM'] in [10,20]: #offline ICM mode
   pm['nspool']=int(6*3600/p.dt_offline); pm['ihfskip']=int(720*3600/p.dt_offline)
   pm['nhot_write']=pm['ihfskip']; pm['dt']=p.dt_offline; pm['wtiminc']=pm['dt']
   pm['itransport_only']=2; pm['nadv']=1; pm['itr_met']=3; pm['ielm_transport']=1; pm['max_subcyc']=20
for i in pm: chparam(fname,i,pm[i]) #update param.nml

fname='wwminput.nml'; sname='{}/{}'.format(p.base,fname); pm={}
if p.flag['WWM']==1 and (not fexist(sname)):
   pm['BEGTC_OUT']=num2date(p.StartT).strftime('%Y%m%d.000000'); pm['BEGTC']="'{}'".format(pm['BEGTC_OUT'])
   pm['ENDTC_OUT']=num2date(p.EndT).strftime('%Y%m%d.000000');   pm['ENDTC']="'{}'".format(pm['ENDTC_OUT'])
   for i in pm: chparam(fname,i,pm[i]) #update wwminput.nml

fname='icm.nml'; sname='{}/{}'.format(p.base,fname); pm={}
pm['iout_icm']=2; pm['iClam']=0; pm['isav_icm']=0; pm['imarsh_icm']=0
if p.flag['ICM']!=0: 
   pm0=read(fname,1)
   if p.flag['ICM'] in [1,10] and (not fexist(sname)): pm['iSRM']=1
   if p.flag['SED']==1: pm['iKe']=1
   if p.flag['ICM_sflux.th.nc']==1: pm['isflux']=1
   if (p.flag['ICM'] in [1,2]): pm['nspool_icm']=24
   if p.flag['ICM'] in [10,20]: pm['nsub']=int(p.dt_offline/150); pm['iKe']=1; pm['nspool_icm']=1
   if p.flag['CLAM']==1: pm['iClam']=1; pm['cFc']='   '.join(['-999']*5); pm['cMTB']='   '.join(['-999']*5)
   if p.flag['SAV']==1: pm['isav_icm']=2; pm['sFc']=-999
   if p.flag['WET']==1: pm['imarsh_icm']=2; pm['vAw']=-999
   if not fexist(sname): #change WSP, WSPn, KC0/KN0/KP0
      for i in [3,4,6,7,11,12]: pm0['WSP'][i]=-999; pm0['WSPn'][i]=-999
      pm0['KC0'][2]=-999; pm0['KN0'][2]=-999; pm0['KP0'][2]=-999;
      for i in ['WSP','WSPn','KC0','KN0','KP0']: pm[i]='  '.join([str(k) for k in pm0[i]])
   for i in pm: chparam(fname,i,pm[i]) #update icm.nml

#----------------------------------------------------------------------
#bctides.in
#----------------------------------------------------------------------
fname='bctides.in'
if p.flag[fname]==1:
   print('writing '+fname)

   #inputs
   bdir=p.bdir+'/FES2014'
   tnames=['O1','K1','Q1','P1','M2','S2','K2','N2']
   bflag=[4,5,4,4]
   Z0=0.0

   #-------------------------------------------------
   #get tidal amplitude and frequency, nodal factor
   #-------------------------------------------------
   ts=read('{}/tide_fac_const/tide_fac_const.npz'.format(bdir)); amp=[]; freq=[]
   for tname in tnames:
       sind=pindex(ts.name==tname.upper())[0]
       amp.append(ts.amp[sind]); freq.append(ts.freq[sind])
   amp=array(amp); freq=array(freq)

   #get nodal factor
   tdir='{}/tide_fac_improved'.format(bdir); t=num2date(p.StartT); HH,DD,MM,YY=t.hour,t.day,t.month,t.year
   fid=open('./tide_fac.in','w+'); fid.write('{}\n{} {} {} {}\n0\n'.format(int(p.EndT-p.StartT),HH,DD,MM,YY)); fid.close()
   os.system('ifx -o tide_fac_improved {}/tf_main.f90 {}/tf_selfe.f90; ./tide_fac_improved <tide_fac.in'.format(tdir,tdir))

   nodal=[]; tear=[]  #read nodal factor
   for tname in tnames:
       lines=[i for i in open('./tide_fac.out','r').readlines() if len(i.split())==3]
       line=[i for i in lines if i.strip().startswith(tname.upper())][0]
       nodal.append(float(line.strip().split()[1]))
       tear.append(float(line.strip().split()[2]))
   os.system('rm tide_fac_improved tide_fac.in tide_fac.out')

   #----------------------------------------------
   #write bctides with tide info
   #----------------------------------------------
   fid=open('./bctides.in','w+')
   fid.write('{} GMT\n'.format(num2date(p.StartT).strftime('%m/%d/%Y %H:%M:%S')))

   #tidal potential, and frequency
   fid.write(' {:d}  50.000 !number of earth tidal potential, cut-off depth for applying tidal potential\n'.format(len(tnames)))
   for i,tname in enumerate(tnames): fid.write('{}\n{} {:<.6f}  {:<.9e}  {:7.5f}  {:.2f}\n'.format(tname,tname[1],amp[i],freq[i],nodal[i],tear[i]))
   fid.write('{} !nbfr\n'.format(len(tnames)+int(Z0!=0)))
   if Z0!=0: fid.write('Z0\n  0.0 1.0 0.0\n')
   for i,tname in enumerate(tnames): fid.write('{}\n  {:<.9e}  {:7.5f}  {:.2f}\n'.format(tname,freq[i],nodal[i],tear[i]))
   fid.write('{} !nope\n'.format(gd.nob))

   #1st bnd
   bstr='1.0 !TEM nudge\n1.0 !SAL nudge'
   if p.flag['SED']==1: bflag.append(3); bstr=bstr+'\n0.1 !SED nudge'
   if p.flag['ICM']!=0: bflag.append(4); bstr=bstr+'\n1.0 !ICM nudge'
   fstr='{} '+'{} '*len(bflag)+'!ocean\n'; fid.write(fstr.format(gd.nobn[0],*bflag))

   #harmonics
   sind=gd.iobn[0]; bxy=gd.lxy[sind]; xi,yi=bxy.T; xi=xi%360; ap=[]
   for m,tname in enumerate(tnames):
        print('compute amp. and pha. for tide {}'.format(tname))
        api=[]
        for n in arange(3):
            if n==0: fname='{}/fes2014b_elevations_extrapolated/ocean_tide_extrapolated/{}.nc'.format(bdir,tname.lower()); an,pn='amplitude','phase'
            if n==1: fname='{}/eastward_velocity/{}.nc'.format(bdir,tname.lower()); an,pn='Ua','Ug'
            if n==2: fname='{}/northward_velocity/{}.nc'.format(bdir,tname.lower());an,pn='Va','Vg'
            C=read(fname,1); lon=array(C.variables['lon'][:]); lat=array(C.variables['lat'][:])
            amp0=array(C.variables[an][:])/100; pha0=array(C.variables[pn][:]); C.close()
            fpn=pha0<0; pha0[fpn]=pha0[fpn]+360
            dxs=unique(diff(lon)); dys=unique(diff(lat))
            if len(dxs)!=1 or len(dys)!=1: sys.exit('{}: lon,lat not uniform specified'.format(fname))
            dx=dxs[0]; dy=dys[0]

            #get interp index (todo, if lon&lat not uniformal interval, do loop to find the right index)
            idx=floor((xi-lon[0])/dx).astype('int'); sind=nonzero((lon[idx]-xi)>0)[0]; idx[sind]=idx[sind]-1
            idy=floor((yi-lat[0])/dy).astype('int'); sind=nonzero((lat[idy]-yi)>0)[0]; idy[sind]=idy[sind]-1
            xrat=(xi-lon[idx])/(lon[idx+1]-lon[idx]); yrat=(yi-lat[idy])/(lat[idy+1]-lat[idy])
            if sum((xrat>1)|(xrat<0)|(yrat>1)|(yrat<0))!=0: sys.exit('xrat or yrat >1 or <0')

            #interp for amp,pha
            apii=[]
            for k in arange(2):
                if k==0: v0=c_[amp0[idy,idx],amp0[idy,idx+1],amp0[idy+1,idx],amp0[idy+1,idx+1]].T; vm=100
                if k==1: v0=c_[pha0[idy,idx],pha0[idy,idx+1],pha0[idy+1,idx],pha0[idy+1,idx+1]].T; vm=370
                for m,v0i in enumerate(v0): #remove junk value
                   fpn=abs(v0i)>1e4; sindn=pindex(fpn)
                   if sindn.size!=0:
                      sindp=pindex(~fpn); sid=near_pts(bxy[sindn],bxy[sindp])
                      v0i[sindn]=v0i[sindp[sid]]; v0[m]=v0i
                vmax=v0.max(axis=0); vmin=v0.min(axis=0)
                if k==1: #deal with phase jump
                   for kk in nonzero(abs(vmax-vmin)>180)[0]:
                       fpn=abs(v0[:,kk]-vmax[kk])>180; v0[fpn,kk]=v0[fpn,kk]+360
                v1=v0[0]*(1-xrat)+v0[1]*xrat; v2=v0[2]*(1-xrat)+v0[3]*xrat; apiii=v1*(1-yrat)+v2*yrat
                sind=nonzero((vmax>vm)*(vmin<=vm)*(vmin>=0))[0]; apiii[sind]=vmin[sind]
                if sum((vmax>vm)*((vmin>vm)|(vmin<0)))!=0: sys.exit('All junks for amp or pha')
                apii.append(apiii)
            api.append(apii)
        ap.append(api)
   ap=array(ap).transpose([1,0,3,2])

   #write tidal amp and pha for uv
   if Z0!=0: fid.write('Z0\n'); [fid.write('0.0 0.0 0.0 0.0\n') for i in arange(nobn)]
   for m,tname in enumerate(tnames):
       fid.write('{}\n'.format(tname.lower()))
       for k in arange(gd.nobn[0]):
           fid.write('{:8.6f} {:.6f} {:8.6f} {:.6f}\n'.format(*ap[1,m,k],*ap[2,m,k]))
   fid.write(bstr); fid.close() #write nudge
elif p.flag[fname]==2:
   print('writing '+fname)
   fid=open('./bctides.in','w+')
   fid.write('{} GMT\n'.format(num2date(p.StartT).strftime('%m/%d/%Y %H:%M:%S')))
   lstr='0 40. ntip\n0 nbfr\n1 nope\n{:d} 4 0 4 4'.format(gd.nobn[0])
   bstr='\n1.0 !TEM nudge\n1.0 !SAL nudge'
   if p.flag['SED']==1: lstr=lstr+' 3'; bstr=bstr+'\n0.1 !SED nudge'
   if p.flag['ICM']!=0: lstr=lstr+' 4'; bstr=bstr+'\n1.0 !ICM nudge'
   fid.write(lstr+bstr); fid.close()

#----------------------------------------------------------------------
#gr3,prop files
#----------------------------------------------------------------------
fnames=('albedo.gr3','windrot_geo2proj.gr3','bedthick.ic', 'diffmax.gr3',)
fvalues=(0.065,         0.0,    5.0,   0.1,)
for fname,fvalue in zip(fnames,fvalues):
    if p.flag[fname]==1:
       print('writing '+fname)
       gd.save(fname,value=fvalue)

fname='rough.gr3'
if p.flag[fname]!=0:
   print('writing '+fname)
   gd.save(fname,value=M.f2(gd.xy,value=M.rough),outfmt='{:16.8f}')

fname='watertype.gr3'
if p.flag[fname]!=0:
   print('writing '+fname)
   vi=M.f2(gd.xy,value=M.watertype.clip(1,8) if p.flag[fname]==1 else M.watertype.clip(1,7))
   gd.save(fname,value=round(vi).astype('int'),outfmt='{:d}')

fname='diffmin.gr3'
if p.flag[fname]==1:
   print('writing '+fname)
   gd.save(fname,value=1e-6)

fname='shapiro.gr3'
if p.flag[fname]==1:
   print('writing '+fname)
   shapiro_max,threshold_slope=0.22,0.025
   slope=gd.compute_gradient(fmt=2)[2]; vi=shapiro_max*tanh(2*slope/threshold_slope); vi[slope<0.005]=0
   gd.save('shapiro.gr3',value=vi)

fname='soil_*.gr3'
if p.flag[fname]==1:
   print('writing '+fname)
   gd.save('soil_conductivity.gr3',value=5)
   vi=ones(gd.np); vi[gd.z>10]=0.1; gd.save('soil_thick.gr3',value=vi)

fname='veg_*.gr3'
if p.flag[fname]==1:
   print('writing '+fname)
   for i in ['h','D','cd','N']: gd.save('veg_{}.gr3'.format(i),value=M.f2(gd.xy,M.attr('veg_'+i))) 

fname='SED_nudge.gr3'
if p.flag['SED']==1 and not fexist(fname): 
   dist=abs(gd.cxy[:,None]-gd.cxy[gd.iobn[0]][None,:]).min(axis=1); x1,x2=[1e3,3e4]
   vi=1.15740741e-05*((dist-x2)/(x1-x2)).clip(0,1); gd.save(fname,value=vi,outfmt='{:16.8e}')

fname='tvd.prop'
if p.flag[fname]==1:
   print('writing '+fname)
   vi=ones(gd.ne); vi[read(p.region+'stream_head.reg').inside(gd.exy)]=0
   gd.save('tvd.prop',value=vi,fmt='{:d}')

fname='SED_hvar_*.ic'
if p.flag[fname]==1:
   print('writing '+fname)
   for i in arange(4): gd.save('SED_hvar_{}.ic'.format(i+1),value=0)

fname='bed_frac_*.ic'
if p.flag[fname]==1:
   print('writing '+fname)
   for i in arange(4): gd.save('bed_frac_{}.ic'.format(i+1),value=M.f2(gd.xy,value=M.SED3D_bedfrac[i]))

fname='hgrid_WWM.gr3'
if p.flag[fname]==1:
   print('writing '+fname)
   gdt=read(p.grd,'hgrid'); gdt.x,gdt.y=gdt.lon,gdt.lat; gdt.split_quads_wwm(fname)

fname='wwmbnd.gr3'
if p.flag[fname]==1:
   print('writing '+fname)
   gdt=read(p.grd,'hgrid'); gdt.dp[:]=0; gdt.dp[gd.iobn[0]]=2; gdt.save(fname)

#----------------------------------------------------------------------
#hotstart.nc
#----------------------------------------------------------------------
fname='hotstart.nc'
if p.flag[fname]==1:
   print('writing '+fname)

   #init. condition for salinity and temp
   tid=abs(M.temp_time-(p.StartT-datenum(num2date(p.StartT).year,1,1))).argmin()
   if (p.StartT>=M.salt_time.min())*(p.StartT<=M.salt_time.max()):
      sid=abs(M.salt_time-p.StartT).argmin()
   else:
      mm=array([num2date(i).month for i in M.salt_time]); it=pindex(mm==num2date(p.StartT).month); sid=it[abs(M.salt_time[it]-p.StartT).argmin()]
   trs=c_[M.f3(M.temp_data[tid])[...,None],M.f3(M.salt_data[sid])[...,None]].astype('float32')

   #write hotstart: init. hydro
   H=zdata(); H.file_format='NETCDF4'; nn,ne,ns,nvrt,ntr=gd.np,gd.ne,gd.ns,vd.nvrt,2
   H.dimname=['node','elem','side','nVert','ntracers','one','two','three','four','five']; H.dims=[nn,ne,ns,nvrt,ntr,1,2,3,4,5]
   for i,k in zip(['time','iths','ifile','nsteps_from_cold'],[0.0,0,1,0]): add_var(H,i,('one',),array(k)) #single 
   for i,k,m in zip(['idry_e','idry_s','idry'],['elem','side','node'],[ne,ns,nn]): add_var(H,i,(k,),zeros(m,'int32')) #idry_e,idry_s,idry
   for i in ['eta2','cumsum_eta']: add_var(H,i,('node',),zeros(nn,'float32')) #eta2, and cumsum_eta
   for i in ['we','su2','sv2','q2','xl','dfv','dfh','dfq1','dfq2']: #2d variables
       dm,npt=['elem',ne] if i=='we' else ['side',ns] if (i in ['su2','sv2']) else ['node',nn]; add_var(H,i,(dm,'nVert'),zeros([npt,nvrt],'float32'))

   #SED3D
   if p.flag['SED']==1:
      print('  add SED3D model')
      H.dimname.extend(['sed_class','nbed', 'MBEDP']); H.dims.extend([4,1,3]); ntr=ntr+4; H.dims[H.dimname.index('ntracers')]=ntr #update dims
      for i in ['SED3D_dp','SED3D_rough']: add_var(H,i,('node',),M.f2(gd.xy,value=M.attr(i)).astype('float32')) #dp, rough
      add_var(H,'SED3D_bed',('elem','nbed','MBEDP'), array([M.f2(gd.exy,value=i) for i in M.SED3D_bed]).T[:,None,:].astype('float32')) #bed
      add_var(H,'SED3D_bedfrac',('elem','nbed','sed_class'), array([M.f2(gd.exy,value=i) for i in M.SED3D_bedfrac]).T[:,None,:].astype('float32')) #bedfrac
      trs=resize(trs,[nn,nvrt,ntr]) #SED state variables

   #ICM
   if p.flag['ICM']!=0:
      print('  add ICM model')
      ntr_icm=21 if (p.flag['ICM'] in [1,10]) else 17
      svars=['PB1','PB2','PB3','RPOC','LPOC','DOC','RPON','LPON','DON','NH4','NO3','RPOP','LPOP','DOP','PO4','COD','DOX','SRPOC','SRPON','SRPOP','PIP']
      bvars=['bPOC','bPON','bPOP','btemp','bstc','bSTR','bThp','bTox','bNH4','bNH4s','bNO3','bPO4','bH2S','bCH4']
      ntr=ntr+ntr_icm; H.dims[H.dimname.index('ntracers')]=ntr #update dims 
      for i in bvars[:3]: add_var(H,i,('elem','three'),array([M.f2(gd.exy,k) for k in M.attr(i)]).T) #bPOM
      for i in bvars[3:]: add_var(H,i,('elem',),M.f2(gd.exy,M.attr(i))) #other SFM variables
      trs=c_[trs,array([M.f3(M.attr(i)).astype('float32') for i in svars[:ntr_icm]]).transpose([1,2,0])] #ICM state variables
      if p.flag['CLAM']==1: add_var(H,'clam',('elem','five'), array([M.f2(gd.exy,i) for i in M.clam]).T)   #CLAM   
      if p.flag['SAV']==1: add_var(H,'sav',('elem','four'), array([M.f2(gd.exy,i) for i in M.sav]).T); add_var(H,'EP', ('elem',), M.f2(gd.exy,M.EP))#SAV

   #write hotstart
   for i in ['tr_nd','tr_nd0']: add_var(H,i,('node','nVert','ntracers'),trs) 
   add_var(H,'tr_el',('elem','nVert','ntracers'),gd.interp_node_to_elem(trs).astype('float32'))
   H.save('hotstart.nc',zlib=True); trs=None

#---------------------------------------------------------------------------------------
#elev2D.th.nc: Ocean boundary nodes are fixed 
#---------------------------------------------------------------------------------------
fname='elev2D.th.nc'
if p.flag[fname]==1:
   print('writing '+fname)
  
   #get elev data (do not change boundary) 
   i1=abs(M.elev_time-p.StartT).argmin(); i2=abs(M.elev_time-p.EndT-2).argmin()
   sindp=near_pts(gd.xy[gd.iobn[0]],M.elev_xy[:])
   mti=M.elev_time[i1:i2]; elev=M.elev_data[:,i1:i2][sindp].T

   #write elev2D.th.nc
   C=zdata(); C.dimname=['nOpenBndNodes','nLevels','nComponents','one','time']; C.dims=[gd.nobn[0],1,1,1,len(mti)]
   add_var(C,'time_step',('one',),array(3600.0)); add_var(C,'time',('time',),(mti-mti[0])*86400)
   add_var(C,'time_series',('time','nOpenBndNodes','nLevels','nComponents'), elev[...,None,None])
   C.save(fname,zlib=True)

#----------------------------------------------------------------------
#TEM_3D.th.nc,  TEM_nu.nc, TEM_nudge.gr3
#----------------------------------------------------------------------
for fname in ['TEM_3D.th.nc','TEM_nu.nc','uv3D.th.nc']:
    if p.flag[fname]==0: continue
    print('writing '+fname)
    nn,ne,ns,nvrt=gd.np,gd.ne,gd.ns,vd.nvrt; fmt=0 if fname.endswith('th.nc') else 1
    dt=0.25 if fname.startswith('uv3D') else 1.0

    #write TEM_nudge.gr3
    if fname=='TEM_nu.nc':
       dist=abs(gd.cxy[:,None]-gd.cxy[gd.iobn[0]][None,:]).min(axis=1); x1,x2=[8e3,4.5e4]; 
       vi=1.15740741e-05*((dist-x2)/(x1-x2)).clip(0,1); gd.save('TEM_nudge.gr3',value=vi,outfmt='{:16.8e}') 
   
    #read hycom database
    C=read(p.hycom,1); ct=C.time/24+datenum(2000,1,1); nrec=C.dims[C.dimname.index('nrec')]
    clon=C.lon[:]; clat=C.lat[:]; cdepth=C.depth[:]; cxy=(clon[None,:]+1j*clat[:,None]).ravel()

    #get node xyz, and get interp indices
    bind=gd.iobn[0] if fmt==0 else pindex(read(fname[:4]+'nudge.gr3').z!=0)
    lx,ly=gd.lxy[bind].T; lz=abs(compute_zcor(vd.sigma[bind],gd.dp[bind])).T; nobn=bind.size
    idx=(lx[:,None]>clon[None,:]).sum(axis=1)-1; ratx=(lx-clon[idx])/(clon[idx+1]-clon[idx]); ratx=ratx[:,None,None]
    idy=(ly[:,None]>clat[None,:]).sum(axis=1)-1; raty=(ly-clat[idy])/(clat[idy+1]-clat[idy]); raty=raty[:,None,None]
    mti=arange(p.StartT,p.EndT+2.0,dt)

    #do interpolation and write netcdf file
    dns=['nOpenBndNodes' if fmt==0 else 'node','nLevels','one','time']; dms=[nobn,nvrt,1,None]
    if fmt==0: dns.append('nComponents'); dms.append(2 if fname.startswith('uv3D') else 1)
    from netCDF4 import Dataset
    fid=Dataset(fname,'w',format='NETCDF4'); fvar=fid.variables
    for i,k in zip(dns,dms): fid.createDimension(i,k)   #define dimension
    mvar='time_series' if fmt==0 else 'tracer_concentration' 
    fid.createVariable('time','float64',('time',)); fvar['time'][:]=(mti-mti[0])*86400.0
    if fmt==0:
       fid.createVariable('time_step','float64',('one',)); fvar['time_step'][0]=dt*86400.0
       fid.createVariable(mvar,'float32',('time','nOpenBndNodes','nLevels','nComponents'),zlib=True) 
    else:
       fid.createVariable('map_to_global_node','int',('node',)); fvar['map_to_global_node'][:]=bind+1 
       fid.createVariable(mvar,'float32',('time','node','nLevels','one'),zlib=True)

    #find stacks and interp
    cvars=['water_temp',] if fname.startswith('TEM') else ['water_u','water_v']
    for it in arange(int(pindex(ct<mti[0]).max()/nrec),int(pindex(ct>mti[-1]).min()/nrec)+1):
        cti=ct[(it*nrec):((it+1)*nrec)]; its=pindex((mti>=cti[0])*(mti<=cti[-1])); i1=its.min(); i2=its.max()+1
        for n,cvar in enumerate(cvars):
            v=C.attr('{}_{}'.format(cvar,it))[:].transpose([2,3,0,1]) #(lat,lon,time,depth)
            print('{}, {}'.format(cvar,num2date(cti[-1])))
            #interp in horizontal
            v=(v[idy,idx]*(1-ratx)+v[idy,idx+1]*ratx)*(1-raty)+(v[idy+1,idx]*(1-ratx)+v[idy+1,idx+1]*ratx)*raty #(node,time,depth)
            v=interpv(v.transpose([2,0,1]),cdepth,lz).transpose([2,1,0]) #(time,node,depth)
            v=interp(cti,v,mti[i1:i2],axis=0) #(time,node,depth)
            if fname.startswith('uv3D'): v=lpfilt(v,dt,0.2) #lpfilter for velocity
            fvar[mvar][i1:i2,:,:,n]=v; fid.sync()
    fid.close(); C.close(); v=None

#----------------------------------------------------------------------
#SAL_3D.th.nc, SAL_nu.nc, SAL_nudge.gr3
#----------------------------------------------------------------------
for fname in ['SAL_3D.th.nc','SAL_nu.nc']:
    if p.flag[fname]==0: continue
    print('writing {}'.format(fname))
    nn,ne,ns,nvrt=gd.np,gd.ne,gd.ns,vd.nvrt; fmt=0 if fname.endswith('th.nc') else 1

    #write SAL_nudge.gr3
    if fname=='SAL_nu.nc':
       dist=abs(gd.cxy[:,None]-gd.cxy[gd.iobn[0]][None,:]).min(axis=1); x1,x2=[8e3,1.35e4]; fnudge=1.15740741e-05
       vi=fnudge*((dist-x2)/(x1-x2)).clip(0,1); vi[read(p.region+'CD_canal.reg').inside(gd.lxy)]=fnudge 
       gd.save('SAL_nudge.gr3',value=vi,outfmt='{:16.8e}')

    #get salinity climatology database, and clip salinity data, and shrink datasize 
    ctime=M.csalt_time[:]; clon=M.csalt_lon[:]; clat=M.csalt_lat[:]; cdepth=M.csalt_depth[:]; csalt=M.csalt_data[:]
    fpz=cdepth<=5; fpv=csalt>31.5;  csalt[fpz[None,:,None,None]*fpv]=31.5
    fpz=(cdepth>5)*(cdepth<=10); fpv=csalt>33; csalt[fpz[None,:,None,None]*fpv]=33

    fpx=pindex((clon>=gd.lon.min())*(clon<=gd.lon.max())); fpy=pindex(clat<=gd.lat.max()) 
    ix1=fpx.min()-1; ix2=fpx.max()+2; iy=fpy.max()+2; 
    clon=clon[ix1:ix2]; clat=clat[:iy]; csalt=csalt[:,:,:iy,ix1:ix2]; cxy=(clon[None,:]+1j*clat[:,None]).ravel()

    for i in arange(ctime.size): #remove nan   
        for k in arange(cdepth.size):
            cv=csalt[i,k].ravel(); fpn=isnan(cv); sindn=pindex(fpn); sindp=pindex(~fpn)
            fp=near_pts(cxy[sindn],cxy[sindp]); cv[sindn]=cv[sindp[fp]]; csalt[i,k]=cv.reshape(csalt.shape[2:]) 

    #interpolation: get node xyz, interp indices, then interp horizontal, vertical and time
    bind=gd.iobn[0] if fmt==0 else pindex(read(fname[:4]+'nudge.gr3').z!=0)
    lx,ly=gd.lxy[bind].T; ly=ly.clip(clat.min(),90); lz=abs(compute_zcor(vd.sigma[bind],gd.dp[bind])).T; nobn=bind.size
    idx=(lx[:,None]>clon[None,:]).sum(axis=1)-1; ratx=(lx-clon[idx])/(clon[idx+1]-clon[idx]); ratx=ratx[None,None,:]
    idy=(ly[:,None]>clat[None,:]).sum(axis=1)-1; raty=(ly-clat[idy])/(clat[idy+1]-clat[idy]); raty=raty[None,None,:]
    v11=csalt[...,idy,idx]; v12=csalt[...,idy,idx+1]; v21=csalt[...,idy+1,idx]; v22=csalt[...,idy+1,idx+1]
    v0=(v11*(1-ratx)+v12*ratx)*(1-raty)+(v21*(1-ratx)+v22*ratx)*raty #horizontal
    v1=interpv(v0.transpose([1,2,0]),cdepth,lz).transpose([2,1,0]) #vertical

    ctime=r_[ctime[-1]-365,ctime,ctime[0]+365]; v1=r_[v1[-1:,...],v1,v1[:1,...]]
    mti=arange(p.StartT,p.EndT+2); doy=array([i-datenum(num2date(i).year,1,1) for i in mti])
    salt=interp(ctime,v1,doy,axis=0)

    #for CD_canal
    if fmt==1:
       fpb=read(p.region+'CD_canal.reg').inside(gd.lxy[bind])
       salt[:,fpb]=interp(M.ET21_time,M.ET21_salt,mti)[:,None,None]

    #write netcdf
    dns=['nOpenBndNodes' if fmt==0 else 'node','nLevels','one','time']; dms=[nobn,nvrt,1,mti.size]
    if fmt==0: dns.append('nComponents'); dms.append(1)
    C=zdata(); C.dimname=dns; C.dims=dms
    add_var(C,'time',('time',),(mti-mti[0])*86400) #add time 
    if fmt==0:
       add_var(C,'time_step',('one',),array(86400.0))
       add_var(C,'time_series',('time','nOpenBndNodes','nLevels','nComponents'),salt[...,None])
    else:
       add_var(C,'map_to_global_node',('node',),bind+1)
       add_var(C,'tracer_concentration',('time','node','nLevels','one'),salt[...,None])
    C.save(fname,zlib=True); C,salt=None,None

#----------------------------------------------------------------------
#ICM_3D.th.nc ICM_nu.nc, ICM_nudge.gr3: based on WOA database
#----------------------------------------------------------------------
for fname in ['ICM_3D.th.nc','ICM_nu.nc']:
    if p.flag[fname]!=1: continue
    print('writing '+fname)

    #inputs
    vnames=['PB1', 'PB2', 'PB3','RPOC','LPOC','DOC','RPON','LPON','DON','NH4', 'NO3', 'RPOP','LPOP','DOP', 'PO4', 'COD','DOX','SRPOC','SRPON','SRPOP','PIP']
    svars =['DOX', 'DOX', 'DOX','DOX', 'DOX', 'DOX','DOX', 'DOX', 'DOX','PO4', 'NO3', 'DOX', 'DOX', 'DOX', 'PO4', 'DOX','DOX' ,'DOX', 'DOX',  'DOX',  'DOX']
    vms   =[0.225, 0.06,   0.0,  1,     0.1,    2,   0.1,   0.01,  0.2,  0.05,  nan ,  0.04, 0.004 ,0.005,  nan,   0.0,  nan,   0.0,    0.0,    0.0,   0.0]
    if p.flag['ICM'] in [2,20]: vnames,svars,vms=vnames[:-4],svars[:-4],vms[:-4]

    #write TEM_nudge.gr3
    if fname=='ICM_nu.nc':
       dist=abs(gd.cxy[:,None]-gd.cxy[gd.iobn[0]][None,:]).min(axis=1); x1,x2=[8e3,1.35e4];
       vi=1.15740741e-05*((dist-x2)/(x1-x2)).clip(0,1); gd.save('ICM_nudge.gr3',value=vi,outfmt='{:16.8e}')

    #read database and remove nan,  do interpolation to schism grid points
    S=read(p.bdir+'/WOA_MBM.npz'); clon=S.lon; clat=S.lat; cdepth=S.depth; S.data=[]
    mti=arange(p.StartT,p.EndT+2); doy=array([i-datenum(num2date(i).year,1,1) for i in mti])
    cxy=clon[:,None]+1j*clat[None,:]; ds=cxy.shape; cxy=r_[cxy.real.ravel(),cxy.imag.ravel()]
    fmt=0 if fname.endswith('th.nc') else 1;  bind=gd.iobn[0] if fmt==0 else pindex(read(fname[:4]+'nudge.gr3').z!=0) 
    lx,ly=gd.lxy[bind].T; lz=abs(compute_zcor(vd.sigma[bind],gd.dp[bind])).T; nobn=bind.size
    idx=(lx[:,None]>clon[None,:]).sum(axis=1)-1; ratx=(lx-clon[idx])/(clon[idx+1]-clon[idx]); ratx=ratx[None,:,None]
    idy=(ly[:,None]>clat[None,:]).sum(axis=1)-1; raty=(ly-clat[idy])/(clat[idy+1]-clat[idy]); raty=raty[None,:,None]
    for svar in ['NO3','PO4','DOX']:
        vs=S.attr(svar)
        #remove nan
        for m in arange(12):
            v=vs[m,...,0].ravel(); fp=isnan(v); sindp=pindex(~fp); sindn=pindex(fp)
            fpn=near_pts(cxy[sindn],cxy[sindp]); v[sindn]=v[sindp[fpn]]; vs[m,:,:,0]=v.reshape(ds)
        for k in arange(cdepth.size-1): v0=vs[...,k]; v1=vs[...,k+1]; fpn=isnan(v1); v1[fpn]=v0[fpn]; vs[...,k+1]=v1 

        #interp
        v11=vs[:,idx,idy]; v12=vs[:,idx+1,idy]; v21=vs[:,idx,idy+1]; v22=vs[:,idx+1,idy+1]
        v0=(v11*(1-ratx)+v12*ratx)*(1-raty)+(v21*(1-ratx)+v22*ratx)*raty #horizontal
        v1=interpv(v0.transpose([2,1,0]),cdepth,lz).transpose([2,1,0]) #vertical
        ctime=r_[S.time[-1]-365,S.time,S.time[0]+365]; v1=r_[v1[-1:,...],v1,v1[:1,...]]
        v2=interp(ctime,v1,doy,axis=0); S.attr(svar,v2.astype('float32'))
    for m, [vname,svar,vm] in enumerate(zip(vnames,svars,vms)):
       v=S.attr(svar); x1=v.min(); x2=v.max(); y1=0.1*vm; y2=vm
       S.data.append(v if isnan(vm) else y1+(y2-y1)*(v-x1)/(x2-x1+1e-8))
    S.data=array(S.data).transpose([1,2,3,0])

    #write files
    dns=['nOpenBndNodes' if fmt==0 else 'node','nLevels','one','time','nComponents']; dms=[nobn,vd.nvrt,1,mti.size,len(vnames)]
    C=zdata(); C.dimname=dns; C.dims=dms
    add_var(C,'time',('time',),(mti-mti[0])*86400) #add time 
    if fmt==0:
       add_var(C,'time_step',('one',),array(86400.0))
       add_var(C,'time_series',('time','nOpenBndNodes','nLevels','nComponents'),S.data)
    else:
       add_var(C,'map_to_global_node',('node',),bind+1)
       add_var(C,'tracer_concentration',('time','node','nLevels','nComponents'),S.data)
    C.save(fname,zlib=True); C,S=None,None

#----------------------------------------------------------------------
#ICM_3D.th.nc
#----------------------------------------------------------------------
fname='ICM_3D.th.nc'
if p.flag[fname]==2:
   print('writing '+fname)

   #inputs
   svars=array(['PB1','PB2','PB3','RPOC','LPOC','DOC','RPON','LPON','DON','NH4','NO3', 'RPOP','LPOP','DOP','PO4','COD','DO','SRPOC','SRPON','SRPOP','PIP'])
   svals=array([0.01, 0.01, 0.01,  0.01, 0.01,  0.01, 0.001, 0.001, 0.001, 0,    0,     1e-4,  1e-4, 1e-4,  0,   0,     0,   0,      0,     0,       0  ])
   if p.flag['ICM'] in [2,20]: svars=svars[:-4]; svals=svals[:-4]
   ctime=M.NEFSC_time; cdepth=M.NEFSC_depth  #saved database
   S={}; S['DO']=M.NEFSC_DO; S['NH4']=M.NEFSC_NH4; S['NO3']=M.NEFSC_NO3; S['PO4']=M.NEFSC_PO4

   #interp
   nobn=gd.nobn[0]; bind=gd.iobn[0]; lz=abs(compute_zcor(vd.sigma[bind],gd.dp[bind])).clip(cdepth.min(),cdepth.max()).T
   mti=arange(p.StartT,p.EndT+2); doy=array([i-datenum(num2date(i).year,1,1)+1 for i in mti])
   nt=len(mti); nvrt=vd.nvrt; trs=[]
   for m,[svar, sv] in enumerate(zip(svars,svals)):
       if svar not in S: trs.append((ones([nvrt,nobn,ctime.size])*sv).astype('float32')); continue #constant values 
       cv=interpv(tile(S[svar][...,None],nobn).transpose([1,2,0]),cdepth,lz).astype('float32'); trs.append(cv)
   trs=array(trs).transpose([3,2,1,0]); ctime=r_[ctime[-1]-365,ctime,ctime[0]+365]; trs=r_[trs[-1:,...],trs,trs[:1,...]]
   trs=interp(ctime,trs,doy,axis=0).astype('float32')

   #write ICM_3D.th.nc
   C=zdata(); C.dimname=['nOpenBndNodes', 'nLevels', 'nComponents', 'one', 'time']; C.dims=[nobn,nvrt,len(svars),1,nt]
   add_var(C,'time_step',('one',),array(86400.0));  add_var(C,'time',('time',),(mti-mti[0])*86400)
   add_var(C,'time_series',('time','nOpenBndNodes','nLevels','nComponents'),trs)
   C.save(fname,zlib=True); C,trs=None,None

#----------------------------------------------------------------------
#ICM_nu.nc, ICM_nudge.gr3
#----------------------------------------------------------------------
fname='ICM_nu.nc'
if p.flag[fname]==2:
   print('writing '+fname) #ICM nudging at bay mouth using CB7.4 Obs

   #write TEM_nudge.gr3
   fnudge=1.15740741e-05; vi=zeros(gd.np); vi[read(p.region+'ICM_nudge.reg').inside(gd.xy)]=fnudge
   gd.save('ICM_nudge.gr3',value=vi,outfmt='{:16.8e}')

   #inputs
   vnames=['PB1',    'PB2',   'PB3','RPOC','LPOC','DOC','RPON','LPON','DON','NH4', 'NO3',  'RPOP','LPOP','DOP', 'PO4', 'COD','DOX','SRPOC','SRPON','SRPOP','PIP']
   svars =['CHLA',   'CHLA',  'CHLA','POC','POC', 'DOC', 'PON','PON', 'DON','NH4', 'NO3',  'POP',  'POP', 'DOP','PO4', 'DON','DO' ,'POC',   'PON', 'POP',  'POP']
   rats  =[0.5/13.3, 0.5/16.6, 0.0,  0.9,   0.1,  1.0,   0.9,   0.1,   1.0,  1.0,   1.0,   0.9,    0.1,   1.0,   1.0,   0.0,  1.0,  0.0,    0.0,    0.0,   0.0]
   if p.flag['ICM'] in [2,20]: vnames,svars,rats=vnames[:-4],svars[:-4],rats[:-4]

   #interp
   i1=abs(M.CB74_time-p.StartT).argmin(); i2=abs(M.CB74_time-p.EndT-2).argmin(); mti=M.CB74_time[i1:i2]; cz=M.CB74_depth
   bind=pindex(read('ICM_nudge.gr3').z!=0); lz=abs(compute_zcor(vd.sigma[bind],gd.dp[bind])).T.clip(cz.min(),cz.max())
   nobn=bind.size; ntr=len(svars); nt=len(mti); nvrt=vd.nvrt
   mys=array([M.attr('CB74_'+svar)[:,i1:i2]*rat for svar, rat in zip(svars,rats)]).transpose([1,0,2]) #interp in time

   #interp vertically, and write ICM_nu.nc 
   from netCDF4 import Dataset; dt=30; irec=0
   fid=Dataset(fname,'w',format='NETCDF4'); fvar=fid.variables; fdim=fid.dimensions    
   dimname=['node', 'nLevels', 'ntracers', 'time']; dims=[nobn,nvrt,ntr,None]
   for i,k in zip(dimname,dims): fid.createDimension(i,k)   #define dimension
   fid.createVariable('time','float64',('time',)); fid.createVariable('map_to_global_node','int',('node',))
   fid.createVariable('tracer_concentration','float32',('time','node','nLevels','ntracers'),zlib=True)
   while(irec<nt): #put variable values
       fpt=arange(irec,min([irec+dt,nt])); trs=zeros([nvrt,nobn,ntr,len(fpt)],'float32')*nan; irec=irec+dt
       for k, zi in enumerate(lz):
           for i in arange(cz.size-1): trs[k,(zi>=cz[i])*(zi<cz[i+1])]=mys[i,:,fpt].T[None,...]
       for k in arange(nvrt-1)[::-1]: fpn=isnan(trs[k]); trs[k][fpn]=trs[k+1][fpn]  #remove nan
       fvar['tracer_concentration'][fpt]=trs.transpose([3,1,0,2])
   fvar['time'][:]=(mti-mti[0])*86400.0; fvar['map_to_global_node'][:]=bind+1
   fid.close(); trs,mys=None,None


#----------------------------------------------------------------------
#ICM_sflux.th.nc: atmosheric loading
#----------------------------------------------------------------------
fname='ICM_sflux.th.nc'
if p.flag[fname]!=0:
   print('writing '+fname)

   #----------------------------------------------------
   #code for P7 atm deposition
   #----------------------------------------------------
   #Input
   svars=['NA','NA','NA','NA','NA','NA','ORGN','ORGN','ORGN','NH4','NO3','ORGP','ORGP','ORGP','PO4','NA','NA', 'NA','ORGN','ORGP','NA']
   srats=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0,  1.0,   0.0,   0.0,   1.0,  1.0,  1.0,   0.0,   0.0,   1.0,  0.0, 0.0, 0.0,  0.0,   0.0,   0.0]

   #read data
   if p.flag['ICM'] in [2,20]: svars,rats=svars[:-4],srats[:-4]
   S=read(p.atmdep,1); S.NO3=S.wetno3+S.dryno3; S.NH4=S.wetnh3+S.drynh3; S.PO4=S.wetpo4; S.ORGN=S.wetorn; S.ORGP=S.wetorp
   fps=S.sind[near_pts(gd.xy,S.xy[:])]; i1=abs(S.time-p.StartT).argmin(); i2=abs(S.time-p.EndT-2).argmin()
   nt=(i2-i1); ntr=len(svars); trs=zeros([ntr,gd.np,nt],'float32')
   for m,[svar,srat] in enumerate(zip(svars,srats)):
       if srat==0: continue
       trs[m]=S.attr(svar)[fps][:,i1:i2]*srat

   #write netcdf
   C=zdata(); C.dimname=['node','time','ntr','one']; C.dims=[gd.np,nt,ntr,1]
   add_var(C,'time_step',('one',),array([86400.0])); 
   add_var(C,'time_series',('time','ntr','node'), trs.transpose([2,0,1]))
   C.save(fname,zlib=True); C,S,trs=None,None,None

   #----------------------------------------------------
   #code for P6 atm deposition
   #----------------------------------------------------
   ##Input
   #svars=['NA','NA','NA','NA','NA','NA','ORGN','ORGN','ORGN','NH4','NO3','ORGP','ORGP','ORGP','PO4','NA','NA', 'NA','ORGN','ORGP','NA']
   #srats=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0,  1.0,   0.0,   0.0,   1.0,  1.0,  1.0,   0.0,   0.0,   1.0,  0.0, 0.0, 0.0,  0.0,   0.0,   0.0]
   #if p.flag['ICM'] in [2,20]: svars,rats=svars[:-4],srats[:-4]
   ##S=read(p.atmdep,1); tm=S.time.max(); ym=num2date(tm).year  #atm depostion database
   #S=read('/sciclone/data10/wangzg/CBP/database/atm_load.npz',1); tm=S.time.max(); ym=num2date(tm).year  #atm depostion database

   ##interp
   #sindp=read(p.region+'estuary.reg').inside(gd.xy,prj=['epsg:26918','epsg:4326']); sinda=near_pts(gd.xy[sindp],c_[S.x,S.y])
   #mti=arange(p.StartT,p.EndT+2); mti=array([datenum(ym,1,1)+i-datenum(num2date(i).year,1,1) if i>tm else i for i in mti])
   #nt=len(mti); ntr=len(svars); trs=zeros([ntr,gd.np,nt],'float32')
   #for m, [svar,srat] in enumerate(zip(svars,srats)):
   #    if srat==0: continue
   #    trs[m,sindp]=(interp(S.time,S.attr(svar),mti,axis=1)*1e3*srat/S.area[:,None])[sinda]
   #    #trs[m,sindp]=(interp(S.time,S.attr(svar),mti,axis=1)*1e-3*srat/S.area[:,None])[sinda]

   ##write netcdf
   #C=zdata(); C.dimname=['node','time','ntr','one']; C.dims=[gd.np,nt,ntr,1]
   #add_var(C,'time_step',('one',),array([86400.0]))
   #add_var(C,'time_series',('time','ntr','node'), trs.transpose([2,0,1]))
   #C.save(fname,zlib=True); C,S,trs=None,None,None
 
#----------------------------------------------------------------------
#ICM_param.nc: write ICM model spatially varying parameters
#----------------------------------------------------------------------
fname='ICM_param.nc'
if p.flag[fname]!=0:
   print('writing '+fname)

   #read grid, get get region indices
   gd=loadz(p.grd).hgrid; gd.compute_ctr()
   sindr=read(p.region+'stream_head_v2.reg').inside(gd.xy)  #upper river region
   #sindo=read(p.region+'estuary_ext.reg').inside(gd.xy,fmt=2)
   sindo=read(p.region+'estuary.reg').inside(gd.xy,fmt=2,prj=['epsg:26918','epsg:4326'])
   fpz0=abs(gd.dp)<1.0        #depth<1m
   fpz=(gd.dp>=1)*(gd.dp<=11) #depth in [1,11]
   bstr=M.f2(gd.xy,value=M.SED_bstr) #sediment bed stress

   #settling velocity: WSP and WSPn
   #limit:   POC,           PON,              POP
   vids=[     3,             6,               11   ]
   vms =[ [0.1, 0.5],    [0.1,0.35],      [0.1,  0.2]] #WSP
   vmns=[ [0.02,0.2],    [0.05,0.2],     [0.01, 0.1]] #WSPn
   ntr=21 if p.flag['ICM'] in [1,10] else 17; WSP=zeros([ntr,gd.np]); WSPn=zeros([ntr,gd.np])
   for i,vm,vmn in zip(vids,vms,vmns):
       vi=(vm[0]+(gd.z-1.0)*diff(vm)/10).clip(*vm); WSP[i]=vi; WSP[i+1]=vi
       vi=minimum(vmn[0]+(gd.z-1.0)*diff(vmn)/10, vmn[1]-diff(vmn)*bstr/0.2).clip(*vmn); WSPn[i]=vi; WSPn[i+1]=vi

   #smaller velocity @upper river
   WSP[:,sindr]=0.1*WSP[:,sindr]; WSPn[:,sindr]=0.1*WSPn[:,sindr]

   #for KC0,KN0,KP0 in the ocean
   KC0=zeros([3,gd.np]); KC0[2]=0.05;  KC0[2,sindo]=0.01
   KN0=zeros([3,gd.np]); KN0[2]=0.05;  KN0[2,sindo]=0.01
   KP0=zeros([3,gd.np]); KP0[2]=0.2;   KP0[2,sindo]=0.01

   #write ICM_param
   S=zdata(); S.WSP=WSP; S.WSPn=WSPn; S.KC0=KC0; S.KN0=KN0; S.KP0=KP0; S.save(fname)

#----------------------------------------
#add ICM modules: SAV, CLAM, wetland
#----------------------------------------
if p.flag[fname]!=0 and (1 in [p.flag['CLAM'], p.flag['SAV'],p.flag['WET']]):
   if p.flag['CLAM']==1:
      S.cpatch0=M.f2(gd.exy,M.cpatch0).astype('int') 
      for m in ['cFc','cMTB']: S.attr(m,array([M.f2(gd.exy,i) for i in M.attr(m)]))
   if p.flag['SAV']==1: S.spatch0=M.f2(gd.exy,M.spatch0).astype('int'); S.sFc=M.f2(gd.exy,M.sFc)
   if p.flag['WET']==1: S.vpatch0=M.f2(gd.exy,M.vpatch0).astype('int'); S.vAw=M.f2(gd.exy,M.vAw)
   S.save(fname)

#----------------------------------------------------------------------
#WW3-frocing: boundary condition for WWM model
#----------------------------------------------------------------------
if p.flag['WWM']==1:
   print('writing WWM forcing files '); bfiles=[]; bname='bndfiles.dat'
   for yy in arange(num2date(p.StartT).year,num2date(p.EndT).year+1):
     for mm in arange(1,13):
         for svar in ['dir','fp','hs','spr','t02']:
             sname='WW3-GLOB-30M_{:04d}{:02d}_{}.nc'.format(yy,mm,svar); fname=p.WW3+'/{}/{}'.format(yy,sname)
             if not fexist(fname): continue
             if fexist(sname): os.remove(sname)
             os.symlink(relpath(fname),sname); bfiles.append(sname)
   [os.remove(bname) if fexist(bname) else None]; fid=open(bname,'w+'); fid.write('\n'.join(bfiles)); fid.close()

#----------------------------------------------------------------------
#sflux
#----------------------------------------------------------------------
fname='sflux'
if p.flag[fname]==1:
   print('writing '+fname)
   tm=[datenum(1979,1,1),datenum(2025,3,31)] #time range of database
   tdir='./sflux'; os.rmdir(tdir) if fexist(tdir) else None; os.mkdir(tdir) #mkdir sflux dir.

   #make links 
   mts=arange(max([tm[0],p.StartT-2]),min([tm[1],p.EndT+2])); svars=['air','rad','prc']
   for irec,mt in enumerate(mts):
       for m,svar in enumerate(svars):
           t=num2date(mt); fname='{}/sflux_{}.{:04d}_{:02d}_{:02d}.nc'.format(p.sflux,svar,t.year,t.month,t.day)
           sname='{}/sflux_{}_1.{:d}.nc'.format(tdir,svar,irec+1)
           #if len(mts)<10000:
           #   sname='{}/sflux_{}_1.{:04d}.nc'.format(tdir,svar,irec+1)
           #else:
           #   sname='{}/sflux_{}_1.{:05d}.nc'.format(tdir,svar,irec+1)
           os.symlink('../'+relpath(fname),sname)
           if m==0 and irec%365==0: print('    sflux: {:04d}-{:02d}-{}'.format(t.year,t.month,t.day))
   fid=open('{}/sflux_inputs.txt'.format(tdir),'w+'); fid.write('&sflux_inputs\n   \n/'); fid.close()

#----------------------------------------------------------------------
#source.nc
#----------------------------------------------------------------------
fname='source.nc'

#common inputs
svars=['temp','salt','clay1','clay2','silt','sand','PB1','PB2','PB3','RPOC','LPOC','DOC',
       'RPON','LPON','DON','NH4','NO23','RPOP','LPOP','DOP','PO4','COD','DO','SRPOC','SRPON','SRPOP','PIP']

#partitioning coefficients for each river basin
c2chl=array([0.075,0.06,0.06]); n2c=array([0.167,0.167,0.167]); p2c=array([0.009,0.009,0.009]) #convert ratios
rivers= ['general','susquehanna','potomac','choptank','james','york','rappahannock','patuxent','chester']; nr=len(rivers)
vsstc = [2.5,       2.5,          2.5,      2.5,       2,5,    2.5,   2.5,           2.5,       2.5]
c2n   = [8,         8,            8,        8,         8,      8,     8,             6.0,       6.0]
fDOC  = [0.7,       0.6,          0.74,     0.67,      0.79,   0.79,  0.64,          0.74,      0.54]
fLPOC = [0.15,      0.15,         0.15,     0.15,      0.15,   0.15,  0.15,          0.15,      0.15]
fRPOC = [0.35,      0.35,         0.35,     0.35,      0.35,   0.35,  0.35,          0.35,      0.35]
fDON  = [0.7,       0.6,          0.74,     0.67,      0.79,   0.79,  0.64,          0.74,      0.54]
fLPON = [0.15,      0.15,         0.15,     0.15,      0.15,   0.15,  0.15,          0.15,      0.15]
fRPON = [0.45,      0.45,         0.45,     0.45,      0.45,   0.45,  0.45,          0.45,      0.45]
fDOP  = [0.35,      0.15,         0.35,     0.355,     0.39,   0.484, 0.228,         0.308,     0.261]
fLPOP = [0.30,      0.15,         0.30,     0.30,      0.30,   0.3,   0.30,          0.30,      0.30]
fRPOP = [0.4,       0.65,         0.4,      0.4,       0.4,    0.4,   0.40,          0.4,       0.40]
fPIP  = [0.6,       0.2,          0.47,     0.7,       0.6,    0.6,   0.6,           0.6,       0.6]
fPB1  = [0.1,       0.1,          0.1,      0.1,       0.1,    0.1,   0.1,           0.1,       0.1]
fPB2  = [0.9,       0.9,          0.9,      0.9,       0.9,    0.9,   0.9,           0.9,       0.9]
fPB3  = [0.01,      0.01,         0.01,     0.01,      0.01,   0.01,  0.01,          0.01,      0.01]
#fPB2  = [0.9,       0.9,          0.1,      0.9,       0.9,    0.9,   0.9,           0.9,       0.1]
#fPB3  = [0.01,      0.01,         0.9,      0.01,      0.01,   0.01,  0.01,          0.01,      0.9]

#--------------------------------------------------------------------------
#Phase-7 WSM loading
#--------------------------------------------------------------------------
if p.flag[fname]==1 and ('p7' in p.source): 
   print('writing '+fname); C=read(p.source,1); ver=int(p.source.replace('_','.').split('.')[-2][1:])

   #-------------------------------------------------------
   #distribution WSM loading for version>=8
   #-------------------------------------------------------
   if C.hasattr('shp'): #loading associated with river network
      #function to search loading point in the downstream
      def search_downstream(sid):
          x,y=S.xys[sid].T; cxy=x+1j*y; flag=S.flag[sid]; sidn=S.next[sid]; P=zdata(); P.xy=[]; t0=sid
          if 1 in flag: #reach grid's boundary: P.xy is the path from init pt to last pt to schism grid
             i0=pindex(flag==1)[0]+1; P.xy=cxy[:i0]
          else:
             pns=[search_downstream(sid) for sid in sidn]; dist=array([sum(abs(diff(i.xy))) for i in pns])
             if len(dist)==0: print(sidn,pns,t0); sys.exit('hanging points out of schism grid')
             P.xy=r_[cxy[:-1],pns[dist.argmin()].xy]; P.dist=sum(abs(diff(P.xy))) #shortest path
          return P

      #get boundary elem: (be, bn, bxy) are boundary elem, side_node,side_xy
      fp=pindex(gd.isdel[:,1]==-1); be=gd.isdel[fp,0]; bn=gd.isidenode[fp]; bxy0=gd.xy[bn].mean(axis=1)
      bxy=vstack([r_[gd.xy[bn[i]],ones([1,2])*nan] for i in arange(len(be))])

      #add flag of inside/outside grid for each points of river network
      S=C.shp; flag=gd.inside_grid(vstack(S.xys)); S.flag=zeros(S.ns,'O')
      for i,xy in enumerate(S.xys): n=len(xy); S.flag[i]=flag[:n]; flag=flag[n:]

      #move flow to river heads (e.g. york)
      rxy=array([[289323.92660350, 4185441.87010731],[305270.77371730, 4195137.15596283]]); rns=['YP4_6750_0001','YM4_6620_0001'] #Pamunkey, Mattaponi
      for xy,rn in zip(rxy,rns):  S.s1.xy[pindex(S.s1.sname==rn)[0]]=gd.exy[be][near_pts(xy[None,:],gd.exy[be])[0]]

      #loading
      nrec=len(C.sname); sinde=zeros(nrec,'int'); fpm=C.stype=='terminal'; fpt=~fpm

      #search for stream points
      print('   searching discharge pts for terminal loads')
      xy0=S.s1.xy[[pindex(S.s1.sname==i)[0] for i in C.sname[fpm]]] #original discharge points of terminal flow
      fpn=gd.inside_grid(xy0)==1; sindm=zeros(len(xy0),'int')
      sindm[fpn]=be[mdist(xy0[fpn],bxy,1,1).argmin(axis=1)] #find the nearest boundary side/elem for pts inside grid
      x,y=xy0[~fpn].T; sindp=abs((x+1j*y)[None,:]-S.p0[:,None]).argmin(axis=0); pxy=[] #sindp is the starting index
      for i in sindp: P=search_downstream(i); pxy.extend(c_[P.xy[-2:].real,P.xy[-2:].imag]); pxy.append(ones(2)*nan)
      sindm[~fpn]=be[mdist(array(pxy),bxy,2,1).argmin(axis=1)]; sinde[fpm]=sindm  #pts outside of domain

      #search for tidal loads
      print('   searching discharge pts for tidal loads')
      s=S.p0[[pindex(S.sname==i)[0] for i in C.sname[fpt]]]; xy0=c_[s.real,s.imag]
      fpn=gd.inside_grid(xy0)==1; sindt=zeros(len(xy0),'int')
      sindt[fpn]=be[mdist(xy0[fpn],bxy,1,1).argmin(axis=1)] #pts inside grid
      x,y=xy0[~fpn].T; sindp=abs((x+1j*y)[None,:]-S.p0[:,None]).argmin(axis=0); pxy=[]
      for i in sindp: P=search_downstream(i); pxy.extend(c_[P.xy[-2:].real,P.xy[-2:].imag]); pxy.append(ones(2)*nan)
      sindt[~fpn]=be[mdist(array(pxy),bxy,2,1).argmin(axis=1)]; sinde[fpt]=sindt #pts outside of domain

      #compute sid, srat, sxy
      ie=unique(sinde); C.sxy=bxy0[[pindex(be==i)[0] for i in ie]]
      C.sid=array([pindex(ie==i) for i in sinde]); C.srat=array([[1.0] for i in sinde])

   #-------------------------------------------------------
   #mapping WSM loading to MBM cells
   #-------------------------------------------------------
   #read data
   if hasattr(C,'wsm'): [C.attr(i,C.wsm.attr(i)) for i in C.wsm.attr()];  [C.attr('sho_'+i,C.sho.attr(i)) for i in C.sho.attr()] #old format

   #move largest source to river head
   #sxy=C.sxy[:]; xy=gd.exy[read(p.region+'river_head_rappahannock.reg').inside(gd.exy)]
   #if len(xy)!=0: ip=C.sid[list(C.sname).index('RU5_6030_0001')]; sxy[ip]=xy[abs(xy[:,0]+1j*xy[:,1]-sxy[ip[0],0]-1j*sxy[ip[0],1]).argmax()]

   #find source element
   ie=gd.ie(); sinde=unique(ie[near_pts(r_[C.sxy,C.sho_sxy],gd.exy[ie])]) #sinde is source element
   eid=near_pts(C.sxy,gd.exy[sinde]); C.eid=array([[eid[i] for i in sid] for sid in C.sid],'O')

   #-----------------------------------
   #watershed loading
   #-----------------------------------
   fpn=sort(pindex((C.time>=(p.StartT-1e-4))*(C.time<(p.EndT+2)))); mtime=C.time[fpn]
   nt,ntr,nsource=len(mtime),len(svars),len(sinde); flow=zeros([nt,nsource]); trs=zeros([nt,ntr,nsource])
   sflow=C.flow[C.river=='susquehanna'].sum(axis=0)[fpn] #susquehanna river flow

   for id, sname in enumerate(C.sname): #each watershed
       river=C.river[id];  rid=rivers.index(river) if (river in rivers) else 0
       #for n,[rat,eid] in enumerate(zip(list(C.srat[id]),C.eid[id])): #each element
       srats=C.srat[id]; eids=C.eid[id]
       if isinstance(srats,float): srats=[srats]
       for n,[rat,eid] in enumerate(zip(srats,eids)): #each element
          #flow, temp, salt
          flowi=C.flow[id,fpn]*rat
          temp=C.wtmp[id,fpn]*flowi*86.4;  DOX=C.doxx[id,fpn]*flowi*86.4 #treat the units as mg/L
          COD=zeros(nt); salt=zeros(nt);
          NH4=C.nh4x[id,fpn]*rat; NO3=C.no3x[id,fpn]*rat; PO4=C.po4x[id,fpn]*rat
          NH4[NH4<0]=0; NO3[NO3<0]=0; PO4[PO4<0]=0; temp[temp<0]=0; DOX[DOX<0]=0

          #compute algal carbon (mg[C]/L * flow)
          PB1=c2chl[0]*(fPB1[rid]*C.chla[id,fpn]*flowi*86.4); PB1[PB1<0]=0
          PB2=c2chl[1]*(fPB2[rid]*C.chla[id,fpn]*flowi*86.4); PB2[PB2<0]=0
          PB3=c2chl[2]*(fPB3[rid]*C.chla[id,fpn]*flowi*86.4); PB3[PB3<0]=0

          #compute nitrogen
          ORGN=C.orgn[id,fpn]*rat-n2c[0]*PB1-n2c[1]*PB2-n2c[2]*PB3; ORGN[ORGN<0]=0
          DON=fDON[rid]*ORGN;   PON=ORGN-DON
          RPON=fRPON[rid]*PON;  LPON=fLPON[rid]*PON;  SRPON=PON-RPON-LPON

          #compute carbon
          ORGC=c2n[rid]*(DON+PON); DOC=fDOC[rid]*ORGC; POC=ORGC-DOC
          RPOC=fRPOC[rid]*POC; LPOC=fLPOC[rid]*POC; SRPOC=POC-RPOC-LPOC

          #compute phosphorus
          ORGP=C.orgp[id,fpn]*rat+C.pipx[id,fpn]*rat-p2c[0]*PB1-p2c[1]*PB2-p2c[2]*PB3; ORGP[ORGP<0]=0
          if river=='susquehanna':
             DOP=fDOP[rid]*ORGP; vm=0.03*flowi*86.4; fp=DOP>vm; DOP[fp]=vm[fp]
             POP=ORGP-DOP; PIP=fPIP[rid]*POP; vm=0.03*flowi*86.4; fp=PIP>vm; PIP[fp]=vm[fp]; POP=POP-PIP
             RPOP=fRPOP[rid]*POP; LPOP=fLPOP[rid]*POP; SRPOP=POP-RPOP-LPOP
          else:
             DOP=fDOP[rid]*ORGP; POP=ORGP-DOP; PIP=fPIP[rid]*POP
             RPOP=(1-fPIP[rid])*fRPOP[rid]*POP; LPOP=(1-fPIP[rid])*fLPOP[rid]*POP; SRPOP=(1-fPIP[rid])*POP-RPOP-LPOP

          #special treatment for susquehanna flow
          if river=='susquehanna':
              fpr=sflow>6500

              sfRPON=fRPON[rid]-0.001638*(sflow[fpr]-6500)/100; sfRPON[sfRPON<=0]=0
              sfLPON=fLPON[rid]-0.000749*(sflow[fpr]-6500)/100; sfLPON[sfLPON<=0]=0
              RPON[fpr]=sfRPON*PON[fpr]; LPON[fpr]=sfLPON*PON[fpr]; SRPON[fpr]=(PON-RPON-LPON)[fpr]

              sfRPOC=fRPOC[rid]-0.001330*(sflow[fpr]-6500)/100; sfRPOC[sfRPOC<=0]=0
              sfLPOC=fLPOC[rid]-0.000764*(sflow[fpr]-6500)/100; sfLPOC[sfLPOC<=0]=0
              RPOC[fpr]=sfRPOC*POC[fpr]; LPOC[fpr]=sfLPOC*POC[fpr]; SRPOC[fpr]=(POC-RPOC-LPOC)[fpr]

              sfRPOP=fRPOP[rid]-0.000949*(sflow[fpr]-6500)/100; sfRPOP[sfRPOP<=0]=0
              sfLPOP=fLPOP[rid]-0.001091*(sflow[fpr]-6500)/100; sfLPOP[sfLPOP<=0]=0
              RPOP[fpr]=sfRPOP*POP[fpr]; LPOP[fpr]=sfLPOP*POP[fpr]; SRPOP[fpr]=((1-fPIP[rid])*POP-RPOP-LPOP)[fpr]

          #compute SED
          sand=C.sand[id,fpn]*rat; silt=C.silt[id,fpn]*rat; clay1=0.0*C.clay[id,fpn]*rat; clay2=1.0*C.clay[id,fpn]*rat

          #add load
          SRPOC[SRPOC<0]=0; SRPON[SRPON<0]=0; SRPOP[SRPOP<0]=0 #make SRPOM conc not negative
          flow[:,eid]=flow[:,eid]+flowi
          trs[:,:,eid]=trs[:,:,eid]+c_[temp,salt,clay1,clay2,silt,sand,PB1,PB2,PB3,RPOC,LPOC,DOC,
                                   RPON,LPON,DON,NH4,NO3,RPOP,LPOP,DOP,PO4,COD,DOX,SRPOC,SRPON,SRPOP,PIP]

   #--------------------------------------------------------------------------
   #add SHO input
   #--------------------------------------------------------------------------
   evars0=['clay1','clay2','silt', 'sand', 'RPOC', 'SRPOC', 'RPON', 'SRPON', 'RPOP', 'SRPOP', 'PIP']
   evars= ['clay' ,'clay' ,'silt', 'sand', 'RPOC', 'G3OC',  'RPON', 'G3ON',  'RPOP', 'G3OP',  'PIP']
   fps=sort(pindex((C.sho_time>=(p.StartT-1e-4))*(C.sho_time<(p.EndT+2)))); fpt=near_pts(C.sho_time[fps],mtime)
   for i, id in enumerate(near_pts(C.sho_sxy,gd.exy[sinde])):
       for evar0,evar in zip(evars0,evars):
           rat=0.5 if evar=='clay' else 1
           itr=svars.index(evar0); trs[fpt,itr,id]=trs[fpt,itr,id]+rat*C.attr('sho_'+evar)[i,fps]

   #--------------------------------------------------------------------------
   #preparing the model input
   #--------------------------------------------------------------------------
   fpn=flow.mean(axis=0)!=0; flow=flow[:,fpn]; trs=trs[...,fpn]; sinde=sinde[fpn]; nsource=len(sinde) #remove zero flows

   #compute conc.
   flow[flow<1.e-8]=1.e-8; trs=trs/(86.4*flow[:,None,:])
   tri=trs[:,0];  tri[tri>40]=40; trs[:,0]=tri   #limit temp value
   tri=trs[:,-5]; tri[tri>20]=20; trs[:,-5]=tri  #limit DO value
   trs[:,2:6]=trs[:,2:6]/1e3                     #convert sediment concentration to g/L

   #check modules
   if p.flag['SED']==0: ntr=ntr-4; tid=r_[arange(2),arange(6,27)]; trs=trs[:,tid,:] #remove SED setup
   if p.flag['ICM']==0: ntr=ntr-21; trs=trs[:,:-21,:]                               #remove ICM setup
   if p.flag['ICM'] in [2,20]: ntr=ntr-4; trs=trs[:,:-4,:]                          #remove ICM's CBPO setup

   #write source.nc
   C=zdata();C.dimname=['nsources','nsinks','ntracers','time_msource','time_vsource','time_vsink','one']; C.dims=[nsource,0,ntr,nt,nt,0,1]
   for i in ['time_step_vsource','time_step_vsink','time_step_msource']: add_var(C,i,('one',),array(86400.0))
   add_var(C,'source_elem',('nsources',),sinde+1); add_var(C,'vsource',('time_vsource','nsources'),flow.astype('float32'))
   add_var(C,'msource',('time_msource','ntracers','nsources'),trs.astype('float32'))
   C.save('source.nc',zlib=True); C,S,flow,trs=None,None,None,None 

#--------------------------------------------------------------------------
#Phase-6 WSM loading
#--------------------------------------------------------------------------
if p.flag[fname]==1 and ('p6' in p.source): 
   print('writing '+fname)
   #--------------------------------------------------------------------------
   #input for NPS and PS loading
   #--------------------------------------------------------------------------
   #read data
   C=loadz(p.source); nps,ps,sho=C.nps,C.ps,C.sho
   lexy=zeros([gd.ne,2]); lexy[gd.fp3]=gd.lxy[gd.elnode[gd.fp3,:3]].mean(axis=1); lexy[gd.fp4]=gd.lxy[gd.elnode[gd.fp4]].mean(axis=1)

   #--------------------------------------------------
   #remove high nutrient concentration in NPS and PS
   for S in [nps,ps]:
       fpf=S.flow==0; fpc=(S.TN!=0)|(S.TP!=0); S.flow[fpf]=1e-12; S.flow[fpf*fpc]=1e-3 #add some base flow

       #smooth the flow and loading
       for vn, vm in zip(['TN','TP','ORGN','ORGP','NH4','NO3','PO4','PIP'], [100,50,100,100,100,100,50,50]):
           if S==ps and vn=='PIP': vn='BOD'
           for m in arange(len(S.sname)):
               flow=S.flow[m].copy(); mass=S.__dict__[vn][m].copy(); mts=nonzero(mass/(86.4*flow)>vm)[0]
               if len(mts)==0: continue

               #fix high concentration at each point
               fmin=0.1
               for n in mts:
                   fm=mass[n]/(86.4*vm); flow[n]=max(flow[n],min(fm,fmin)) #total flow needed, and add extra flow <0.1
                   if fm<fmin: continue #if the needed flow is <fmin

                   #if the needed flow is > fmin. Then distribute the total loading
                   for k in arange(1,15): #search flow around anomly
                       t1=(n-k); t2=(n+k+1)
                       if sum(flow[t1:t2])>fm: break
                   ftotal=sum(flow[t1:t2])  #total flow available in the time range

                   #distribute loading
                   flow[t1:t2]=flow[t1:t2]+max((fm-ftotal),0)/(t2-t1) #add extra flow if ftotal<fm
                   dm=mass[n]; mass[n]=0; mass[t1:t2]=mass[t1:t2]+dm*flow[t1:t2]/flow[t1:t2].sum() #distribute the loading proportionally to flow

               S.flow[m]=flow; S.__dict__[vn][m]=mass #update flow and mass
   #--------------------------------------------------

   #pre-proc
   mtime=arange(p.StartT,p.EndT); nt,ntr,nsource=len(mtime),len(svars),len(C.sinde)
   fpn=sort(nonzero((nps.time>=mtime[0])*(nps.time<=mtime[-1]))[0])  #time flag for NPS
   fpp=sort(nonzero((ps.time>=mtime[0])*(ps.time<=mtime[-1]))[0])    #time flag for PS
   fps=sort(nonzero((sho.time>=mtime[0])*(sho.time<=mtime[-1]))[0])  #time flag for SHO
   sinde=near_pts(C.xy,lexy) #grid elements

   flow=zeros([nt,nsource]); trs=zeros([nt,ntr,nsource])

   #collect sources from NPS
   nps.rivers=array([C.rivers[list(C.RiverSeg).index(i[7:] if len(i.strip())==20 else i.strip())] for i in nps.sname])
   sflow=nps.flow[nps.rivers=='susquehanna'].sum(axis=0)[fpn] #susquehanna river flow

   for k,[rats,ids] in enumerate(zip(C.nrat,C.nid)):   #each grid elements
       if len(ids)==0: continue                        #no NPS into this elements
       for n,[rat,id] in enumerate(zip(rats,ids)):     #each nps
           river=nps.rivers[id]; rid=rivers.index(river) #river basin

           #add flow,temp,salt
           flowi=nps.flow[id,fpn]*rat
           temp=nps.temp[id,fpn]*flowi*86.4;  DOX=nps.DO[id,fpn]*flowi*86.4
           COD=zeros(nt); salt=zeros(nt);
           NH4=nps.NH4[id,fpn]*rat; NO3=nps.NO3[id,fpn]*rat; PO4=nps.PO4[id,fpn]*rat
           NH4[NH4<0]=0; NO3[NO3<0]=0; PO4[PO4<0]=0; temp[temp<0]=0; DOX[DOX<0]=0

           #compute algal carbon (mg[C]/L * flow)
           PB1=c2chl[0]*(fPB1[rid]*nps.chla[id,fpn]*flowi*86.4); PB1[PB1<0]=0
           PB2=c2chl[1]*(fPB2[rid]*nps.chla[id,fpn]*flowi*86.4); PB2[PB2<0]=0
           PB3=c2chl[2]*(fPB3[rid]*nps.chla[id,fpn]*flowi*86.4); PB3[PB3<0]=0

           #compute nitrogen
           ORGN=nps.ORGN[id,fpn]*rat-n2c[0]*PB1-n2c[1]*PB2-n2c[2]*PB3; ORGN[ORGN<0]=0
           DON=fDON[rid]*ORGN; PON=ORGN-DON
           RPON=fRPON[rid]*PON;  LPON=fLPON[rid]*PON;  SRPON=PON-RPON-LPON

           #compute carbon
           ORGC=c2n[rid]*(DON+PON); DOC=fDOC[rid]*ORGC; POC=ORGC-DOC
           RPOC=fRPOC[rid]*POC; LPOC=fLPOC[rid]*POC; SRPOC=POC-RPOC-LPOC

           #compute phosphorus
           ORGP=nps.ORGP[id,fpn]*rat+nps.PIP[id,fpn]*rat-p2c[0]*PB1-p2c[1]*PB2-p2c[2]*PB3; ORGP[ORGP<0]=0
           DOP=fDOP[rid]*ORGP; POP=ORGP-DOP; PIP=fPIP[rid]*POP
           RPOP=(1-fPIP[rid])*fRPOP[rid]*POP; LPOP=(1-fPIP[rid])*fLPOP[rid]*POP; SRPOP=(1-fPIP[rid])*POP-RPOP-LPOP

           #special treatment for susquehanna flow
           if river=='susquehanna':
               fpr=sflow>6500

               sfRPON=fRPON[rid]-0.001638*(sflow[fpr]-6500)/100; sfRPON[sfRPON<=0]=0
               sfLPON=fLPON[rid]-0.000749*(sflow[fpr]-6500)/100; sfLPON[sfLPON<=0]=0
               RPON[fpr]=sfRPON*PON[fpr]; LPON[fpr]=sfLPON*PON[fpr]; SRPON[fpr]=(PON-RPON-LPON)[fpr]

               sfRPOC=fRPOC[rid]-0.001330*(sflow[fpr]-6500)/100; sfRPOC[sfRPOC<=0]=0
               sfLPOC=fLPOC[rid]-0.000764*(sflow[fpr]-6500)/100; sfLPOC[sfLPOC<=0]=0
               RPOC[fpr]=sfRPOC*POC[fpr]; LPOC[fpr]=sfLPOC*POC[fpr]; SRPOC[fpr]=(POC-RPOC-LPOC)[fpr]

               sfRPOP=fRPOP[rid]-0.000949*(sflow[fpr]-6500)/100; sfRPOP[sfRPOP<=0]=0
               sfLPOP=fLPOP[rid]-0.001091*(sflow[fpr]-6500)/100; sfLPOP[sfLPOP<=0]=0
               RPOP[fpr]=sfRPOP*POP[fpr]; LPOP[fpr]=sfLPOP*POP[fpr]; SRPOP[fpr]=((1-fPIP[rid])*POP-RPOP-LPOP)[fpr]

           #compute SED
           sand=nps.sand[id,fpn]*rat; silt=nps.silt[id,fpn]*rat; clay1=0.0*nps.clay[id,fpn]*rat; clay2=1.0*nps.clay[id,fpn]*rat

           #add nps load
           flow[:,k]=flow[:,k]+flowi
           trs[:,:,k]=trs[:,:,k]+c_[temp,salt,clay1,clay2,silt,sand,PB1,PB2,PB3,RPOC,LPOC,DOC,
                                    RPON,LPON,DON,NH4,NO3,RPOP,LPOP,DOP,PO4,COD,DOX,SRPOC,SRPON,SRPOP,PIP]

   #-------------------------------------------------------------------------
   # PS input: for adding PS load
   #-------------------------------------------------------------------------
   c2b=10.0; c2n=18.9    #conversion from BOD/Nitrogen to Carbon
   fRPOC=0.04; fLPOC=0.15; fDOC=0.8
   fRPON=0.28; fLPON=0.15; fDON=0.5
   fRPOP=0.42; fLPOP=0.07; fDOP=0.4

   for k,[rats,ids] in enumerate(zip(C.prat,C.pid)):   #each grid elements
       if len(ids)==0: continue                        #no PS into this elements
       for n,[rat,id] in enumerate(zip(rats,ids)):     #each nps
           #add flow,temp,salt
           flowi=ps.flow[id,fpp]*rat; zn=zeros(nt)
           temp=zn; salt=zn; PB1=zn; PB2=zn; PB3=zn; PIP=zn
           COD=zn; DOX=ps.DO[id,fpp]*rat; TSS=ps.TSS[id,fpp]*rat
           clay1,clay2,silt,sand=0.05*TSS,0.05*TSS,0.45*TSS,0.45*TSS

           #compute carbon, nitrogen, phosphorus
           NH4=ps.NH4[id,fpp]*rat; NO3=ps.NO3[id,fpp]*rat;   PO4=ps.PO4[id,fpp]*rat
           BOD=ps.BOD[id,fpp]*rat; ORGN=ps.ORGN[id,fpp]*rat; ORGP=ps.ORGP[id,fpp]*rat
           NH4[NH4<0]=0; NO3[NO3<0]=0; PO4[PO4<0]=0; BOD[BOD<0]=0; ORGN[ORGN<0]=0; ORGP[ORGP<0]=0

           fp=(BOD==0)*(ORGN>0); ORGC=c2b*BOD;  ORGC[fp]=c2n*ORGN[fp]
           RPOC=fRPOC*ORGC; LPOC=fLPOC*ORGC; DOC=fDOC*ORGC; SRPOC=ORGC-RPOC-LPOC-DOC
           RPON=fRPON*ORGN; LPON=fLPON*ORGN; DON=fDON*ORGN; SRPON=ORGN-RPON-LPON-DON
           RPOP=fRPOP*ORGP; LPOP=fLPOP*ORGP; DOP=fDOP*ORGP; SRPOP=ORGP-RPOP-LPOP-DOP

           #add ps load
           flow[:,k]=flow[:,k]+flowi
           trs[:,:,k]=trs[:,:,k]+c_[temp,salt,clay1,clay2,silt,sand,PB1,PB2,PB3,RPOC,LPOC,DOC,
                                    RPON,LPON,DON,NH4,NO3,RPOP,LPOP,DOP,PO4,COD,DOX,SRPOC,SRPON,SRPOP,PIP]

   #-------------------------------------------------------------------------
   # adding SHO load
   #-------------------------------------------------------------------------
   fRPOC=0.0;  fLPOC=0.0;  fDOC=0.0  #partition of TC
   fRPON=0.0;  fLPON=0.0;  fDON=0.0  #partition of ORGN (=TN)
   fRPOP=0.0;  fLPOP=0.0;  fDOP=0.0  #partition of ORGP
   for k,[rats,ids] in enumerate(zip(C.srat,C.sid)):   #each grid elements
       if len(ids)==0: continue                        #no SHO into this elements
       for n,[rat,id] in enumerate(zip(rats,ids)):     #each nps
           #add temp,salt, phyto, dissolved nutrients, DO
           zn=zeros(nt); temp=zn; salt=zn; PB1=zn; PB2=zn; PB3=zn; NO3=zn; NH4=zn; PO4=zn; COD=zn; DOX=zn

           #for sediment
           clay=sho.clay[id,fps]*rat; clay1,clay2=0.5*clay,0.5*clay; silt=sho.silt[id,fps]*rat; sand=sho.sand[id,fps]*rat

           #carbon
           ORGC=sho.TC[id,fps]*rat;   RPOC=fRPOC*ORGC; LPOC=fLPOC*ORGC; DOC=fDOC*ORGC; SRPOC=ORGC-RPOC-LPOC-DOC
           ORGN=sho.ORGN[id,fps]*rat; RPON=fRPON*ORGN; LPON=fLPON*ORGN; DON=fDON*ORGN; SRPON=ORGN-RPON-LPON-DON
           ORGP=sho.ORGP[id,fps]*rat; RPOP=fRPOP*ORGP; LPOP=fLPOP*ORGP; DOP=fDOP*ORGP; SRPOP=ORGP-RPOP-LPOP-DOP; PIP=sho.PIP[id,fps]*rat

           #add SHO load
           trs[:,:,k]=trs[:,:,k]+c_[temp,salt,clay1,clay2,silt,sand,PB1,PB2,PB3,RPOC,LPOC,DOC,
                                    RPON,LPON,DON,NH4,NO3,RPOP,LPOP,DOP,PO4,COD,DOX,SRPOC,SRPON,SRPOP,PIP]

   #-------------------------------------------------------------------------
   #convert mass load to concentration
   #-------------------------------------------------------------------------
   #combine loading at each element
   csinde=unique(sinde); nsource=len(csinde); cflow=zeros([nt,nsource]).astype('float32'); ctrs=zeros([nt,ntr,nsource]).astype('float32')
   for k,ie in enumerate(csinde): fpe=sinde==ie; cflow[:,k]=flow[:,fpe].sum(axis=1); ctrs[...,k]=trs[...,fpe].sum(axis=2)
   sinde,flow,trs=csinde,cflow,ctrs; csinde,cflow,ctrs=0,0,0

   #--------------------------------------------------------------------------
   #preparing the model input
   #--------------------------------------------------------------------------
   #compute conc.
   flow[flow<1.e-8]=1.e-8; trs=trs/(86.4*flow[:,None,:])
   tri=trs[:,0]; tri[tri>40]=40; trs[:,0]=tri #limit temp value
   tri=trs[:,-5]; tri[tri>20]=20; trs[:,-5]=tri  #limit DO value
   trs[:,2:6]=trs[:,2:6]/1e3 #convert sediment concentration to g/L

   #check modules
   if p.flag['SED']==0: ntr=ntr-4; tid=r_[arange(2),arange(6,27)]; trs=trs[:,tid,:] #remove SED setup
   if p.flag['ICM']==0: ntr=ntr-21; trs=trs[:,:-21,:] #remove ICM setup
   if p.flag['ICM'] in [2,20]: ntr=ntr-4; trs=trs[:,:-4,:] #remove ICM's CBPO setup

   #write source.nc
   nd=zdata()
   nd.dimname=['nsources','nsinks','ntracers','time_msource','time_vsource','time_vsink','one']
   nd.dims=[nsource,0,ntr,nt,nt,0,1]

   vi=zdata(); vi.dimname=('nsources',); vi.val=sinde+1; nd.source_elem=vi
   vi=zdata(); vi.dimname=('time_vsource','nsources'); vi.val=flow.astype('float32'); nd.vsource=vi
   vi=zdata(); vi.dimname=('time_msource','ntracers','nsources'); vi.val=trs.astype('float32'); nd.msource=vi
   vi=zdata(); vi.dimname=('one',); vi.val=array(86400.0); nd.time_step_msource=vi
   vi=zdata(); vi.dimname=('one',); vi.val=array(86400.0); nd.time_step_vsource=vi
   vi=zdata(); vi.dimname=('one',); vi.val=array(1e10);    nd.time_step_vsink=vi
   WriteNC('source.nc',nd,zlib=True)

#----------------------------------------------------------------------
#change grid projection for WWM
#----------------------------------------------------------------------
if p.flag['WWM']==1: os.remove('hgrid.gr3'); os.symlink('hgrid.ll','hgrid.gr3')
