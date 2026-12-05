!   Compute maxelev and filter out abnormal elevations
!   Copyright 2014 College of William and Mary
!
!   Licensed under the Apache License, Version 2.0 (the "License");
!   you may not use this file except in compliance with the License.
!   You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
!   Unless required by applicable law or agreed to in writing, software
!   distributed under the License is distributed on an "AS IS" BASIS,
!   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!   See the License for the specific language governing permissions and
!   limitations under the License.

!
!****************************************************************************************

!	Read nc outputs from scribe I/O versions for multiple files at all nodes
!       Works for mixed tri/quad outputs on NODE based vars.
!       Inputs: screen; out2d*.nc; hgrid.gr3&vgrid.in (in this dir or ../)
!       Outputs: elev_max.gr3
!****************************************************************************************
!     ifx -O2 -assume byterecl -o compute_maxelev.exe ./UtilLib/extract_mod2.f90 ./UtilLib/schism_geometry.f90 ./UtilLib/compute_zcor.f90 compute_maxelev.f90 -I$NETCDF/include  -I$NETCDF_FORTRAN/include -L$NETCDF_FORTRAN/lib -L$NETCDF/lib -lnetcdf -lnetcdff

      program read_out
      use netcdf
      use extract_mod2
      use schism_geometry_mod
      use compute_zcor

!      parameter(nbyte=4)
      character(len=30) :: file63,varname,varname2,outname(3),file62,file64
      character(len=12) :: it_char
!      character*48 data_format
      logical::lexist,lexist2
      integer :: nx(4,4,3),dimids(100),idims(100)
      allocatable :: sigma(:),cs(:),ztot(:)
      allocatable :: outvar(:,:,:),out(:,:,:),icum(:,:,:),eta2(:),ztmp(:,:)
      allocatable :: xcj(:),ycj(:),dp(:),dps(:),kbs(:),xctr(:),yctr(:),dpe(:),kbe(:)
      allocatable :: zs(:,:),ze(:,:),idry(:),outs(:,:,:),oute(:,:,:),rstat2d(:,:),rviolator(:),time_stat(:)
      allocatable :: ic3(:,:),isdel(:,:),isidenode(:,:),kbp(:),sigma_lcl(:,:),kbp00(:)
      integer, allocatable :: elside(:,:),idry_e(:),nne(:),indel(:,:),iviolator(:)
      integer,allocatable :: i34(:),elnode(:,:),is_bnd(:),is_bnd_cell(:),is_near_bnd(:)
      integer :: char_len,start_2d(2),start_3d(3),start_4d(4), &
     &count_2d(2),count_3d(3),count_4d(4)
      real*8,allocatable :: timeout(:),xnd(:),ynd(:)

      integer :: icomp_stats(3)

      varname='elevation'
      varname=adjustl(varname); len_var=len_trim(varname)
      ivs=1
      inode_ele=0
      iinitial=1
      is_elev=1 
      
      print*, 'Input start and end stack # to read:'
      read(*,*) iday1,iday2
      print*, '<<<<<start and end stack #: ',iday1,iday2

!...  Read hgrid.gr3 and compute exterior bnd
      open(14,file='hgrid.gr3',status='old')
      read(14,*); read(14,*)ne,np
      allocate(is_bnd(np),is_bnd_cell(ne),is_near_bnd(np))
      is_bnd=0
      do i=1,np
        read(14,*)
      enddo 
      do i=1,ne
        read(14,*)
      enddo
      read(14,*)nope
      read(14,*)neta
      do k=1,nope
        read(14,*) nond
        do i=1,nond
          read(14,*) iond
          is_bnd(iond)=1
        enddo
      enddo

!     Land bnds (including islands)
      read(14,*) nland
      read(14,*) nvel !total #
      do k=1,nland
        read(14,*)nlnd
        do i=1,nlnd
          read(14,*)ilnd
          is_bnd(ilnd)=1
        enddo !i
      enddo !k

      close(14)

!...  Get basic info from out2d*.nc
      !Returned vars: ne,np,ns,nrec,[xnd ynd dp](np),
      !elnode,i34,nvrt,h0,dtout,kbp
      call get_dims(iday1,np,ne,ns,nvrt,h0)
      allocate(xnd(np),ynd(np),dp(np),kbp(np),i34(ne),elnode(4,ne),stat=istat)
      if(istat/=0) stop 'alloc (1)'
      call readheader(iday1,np,ne,ns,kbp,i34,elnode,nrec,xnd,ynd,dp,dtout)

      print*
      print*, 'After header:',ne,np,nrec,i34(ne),elnode(1:i34(ne),ne),nvrt,h0,xnd(np),ynd(np),dp(np) !,start_time

      ! Compute geometry
      allocate(nne(np))
      do k=3,4
        do i=1,k
          do j=1,k-1
            nx(k,i,j)=i+j
            if(nx(k,i,j)>k) nx(k,i,j)=nx(k,i,j)-k
            if(nx(k,i,j)<1.or.nx(k,i,j)>k) then
              write(*,*)'nx wrong',i,j,k,nx(k,i,j)
              stop
            endif
          enddo !j
        enddo !i
      enddo !k

      nne=0
      do i=1,ne
        do j=1,i34(i)
          nd=elnode(j,i)
          nne(nd)=nne(nd)+1
        enddo
      enddo
      mnei=maxval(nne)

      allocate(indel(mnei,np),stat=istat)
      if(istat/=0) stop 'Failed to alloc. indel'
      nne=0
      do i=1,ne
        do j=1,i34(i)
          nd=elnode(j,i)
          nne(nd)=nne(nd)+1
          if(nne(nd)>mnei) then
            write(*,*)'Too many neighbors',nd
            stop
          endif
          indel(nne(nd),nd)=i
        enddo
      enddo !i

      !Mark bnd elem on the exterior bnd
      is_bnd_cell=0
      is_near_bnd=0
      do i=1,ne
        if(any(is_bnd(elnode(1:i34(i),i))/=0)) then
          !is_bnd_cell(i)=1
          is_near_bnd(elnode(1:i34(i),i))=1
        endif
      enddo !i

!      print*, 'Marker:',is_near_bnd(2526373),is_bnd(2526373)

      call compute_nside(np,ne,i34,elnode(1:4,1:ne),ns2)
      if(ns2/=ns) then
        write(*,*)'Mismatch in side:',ns2,ns
        stop
      endif
      allocate(ic3(4,ne),elside(4,ne),isdel(2,ns2),isidenode(2,ns2),xcj(ns2),ycj(ns2),stat=istat)
      if(istat/=0) stop 'Allocation error: side(0)'
      call schism_geometry_single(np,ne,ns2,real(xnd),real(ynd),i34,elnode(1:4,1:ne),ic3(1:4,1:ne), &
     &elside(1:4,1:ne),isdel,isidenode,xcj,ycj)

      !For dimensioning purpose
      if(np>ns.or.ne>ns) stop 'ns is not largest'

      last_dim=np

      allocate(idry_e(ne),rstat2d(3,ne),time_stat(np),ztot(nvrt),sigma(nvrt),sigma_lcl(nvrt,np), &
     &outvar(nvrt,last_dim,ivs),eta2(np),idry(np),ztmp(nvrt,np),timeout(nrec), &
     &rviolator(ne),iviolator(ne),kbp00(np))
      outvar=-huge(1.0) !test mem

!     Read vgrid.in
      call get_vgrid_single('vgrid.in',np,nvrt,ivcor,kz,h_s,h_c,theta_b,theta_f,ztot,sigma,sigma_lcl,kbp)

!     Calculate kbp00
      if(ivcor==1) then
        kbp00=kbp
      else
        do i=1,np
          call zcor_SZ_single(dp(i),1.e8,h0,h_s,h_c,theta_b,theta_f,kz,nvrt,ztot,sigma, &
     &ztmp(:,i),idry2,kbp00(i))
        enddo !i
      endif !ivcor
      
!...  Time iteration
!...
      outvar=-99 !init.
      ztmp=-99
      time_stat=-99 !timing of max
      if(iinitial==1) then
        print*,'setting initial elev = -dp for all (dry and wet) nodes'
        rstat2d(1,1:np)=-dp !for elev, min is -h
        rstat2d(2,1:np)=-dp !for elev, max is -h
        rstat2d(3,1:np)=-dp !for elev, mean is -h
      else
        if (icomp_stats(1)==1) then  !min
          rstat2d(1,:)=huge(1.0)
        elseif (icomp_stats(2)==1) then !max
          rstat2d(2,:)=-huge(1.0)
        elseif (icomp_stats(3)==1) then !avg
          rstat2d(3,:)=0.0
        endif
      endif

      do iday=iday1,iday2 
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      write(it_char,'(i12)')iday
      it_char=adjustl(it_char)
      leng=len_trim(it_char)
      file62='out2d_'//it_char(1:leng)//'.nc'
      iret=nf90_open(trim(adjustl(file62)),NF90_NOWRITE,ncid4)
      if(iret/=nf90_NoErr) stop 'Failed to open file62'
      !time is double
      iret=nf90_inq_varid(ncid4,'time',itime_id)
      iret=nf90_get_var(ncid4,itime_id,timeout,(/1/),(/nrec/))
      print*, 'time=',timeout !,trim(adjustl(file63))
 
      !Find nc file
      file63=varname(1:len_var)//'_'//it_char(1:leng)//'.nc'
      if(ivs==2) then
        if(varname(len_var:len_var).ne."X") stop 'Vector name must end with X'
        varname2=varname(1:len_var-1)//'Y'
      endif
      inquire(file=file63,exist=lexist)
      if(lexist) then
        i23d=2 !3D var
        if(ivs==2) then
          file64=varname2(1:len_var)//'_'//it_char(1:leng)//'.nc'
          inquire(file=file64,exist=lexist2)
          if(.not.lexist2) then
            print*, 'Missing y-component:',file64
            print*, file63
            stop
          endif
        endif
      else
        i23d=1 !2D
        file63=file62
        file64=file62
      endif

      iret=nf90_open(trim(adjustl(file63)),NF90_NOWRITE,ncid)
      if(iret/=nf90_NoErr) stop 'Failed to open file63'
      iret=nf90_inq_varid(ncid,varname(1:len_var),ivarid1)
      if(iret/=nf90_NoErr) stop 'Var not found'
      iret=nf90_Inquire_Variable(ncid,ivarid1,ndims=ndims,dimids=dimids)
      if(ndims>100) stop 'increase dimension of dimids & idims'
      do i=1,ndims
       iret=nf90_Inquire_Dimension(ncid,dimids(i),len=idims(i))
      enddo !i
      npes=idims(ndims-1) !np|ne|ns
      if(npes/=np.and.npes/=ne) stop 'can only handle node- or elem-based'
!'
      if(idims(ndims)/=nrec) stop 'last dim is not time'

      if(ivs==2) then !vector
        iret=nf90_open(trim(adjustl(file64)),NF90_NOWRITE,ncid2)
        if(iret/=nf90_NoErr) stop 'Failed to open file64'
        iret=nf90_inq_varid(ncid2,varname2(1:len_var),ivarid2)
        if(iret/=nf90_NoErr) stop 'Var2 not found'
      endif !ivs

      do irec=1,nrec
        !Get elev
        iret=nf90_inq_varid(ncid4,'elevation',itmp)
        start_2d(1)=1; start_2d(2)=irec
        count_2d(1)=np; count_2d(2)=1
        iret=nf90_get_var(ncid4,itmp,eta2,start_2d,count_2d)

        if(i23d==1) then !2D
          start_2d(1)=1; start_2d(2)=irec
          count_2d(1)=npes; count_2d(2)=1
          iret=nf90_get_var(ncid,ivarid1,outvar(1,1:npes,1),start_2d,count_2d)
          if(ivs==2) iret=nf90_get_var(ncid2,ivarid2,outvar(1,1:npes,2),start_2d,count_2d)
        else !3D
          start_3d(1:2)=1; start_3d(3)=irec
          count_3d(1)=nvrt; count_3d(2)=npes; count_3d(3)=1
          iret=nf90_get_var(ncid,ivarid1,outvar(:,1:npes,1),start_3d,count_3d)
          if(ivs==2) iret=nf90_get_var(ncid2,ivarid2,outvar(:,1:npes,2),start_3d,count_3d)
        endif 

        !Available now: outvar(nvrt,np,ivs), eta2(np)
        if(i23d==1) then !2D
              !Mark wet elem
              do i=1,ne
                if(minval(eta2(elnode(1:i34(i),i))+dp(elnode(1:i34(i),i)))>h0) then
                  idry_e(i)=0
                else
                  idry_e(i)=1
                endif 
              enddo !i

              do i=1,ne
                if(idry_e(i)/=0) cycle
                 
                !Wet
                ifl=1 !isolated wet
                loop2: do j=1,i34(i)
                  nd=elnode(j,i)
                  do m=1,nne(nd)
                    ie=indel(m,nd)
                    if(i/=ne.and.idry_e(ie)==0) then
                      ifl=0
                      exit loop2
                    endif
                  enddo !m
                enddo loop2 !j

                if(ifl==0) then ! not isolated wet elem
                  do j=1,i34(i)
                    nd=elnode(j,i)
                    tmp=outvar(1,nd,1)
                    !Check if near ext bnd
                    if(tmp+dp(nd)>h0.and.is_near_bnd(nd)==0) then
                      if(rstat2d(2,nd)<tmp) then
                        rstat2d(2,nd)=tmp
                        time_stat(nd)=timeout(irec)/86400 !days
                      endif
                    endif !any
                  enddo !j
                endif !ifl
              enddo !i=1,ne 
        else !3D 
          stop 'No 3D'
        endif !i23d
      enddo !irec
      iret=nf90_close(ncid)
      iret=nf90_close(ncid4)
      if(ivs==2) iret=nf90_close(ncid2)

!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      enddo !iday
      
      nrec_total=nrec*(iday2-iday1+1)
      if(icomp_stats(3)==1) then
        rstat2d(3,:)=rstat2d(3,:)/real(nrec_total)
      endif
      print*, '<<<<<total rec: ', nrec_total

      do k=2,2
        open(12,file=trim(adjustl(varname))//'_max.gr3',status='replace')
        write(12,*)iday1,iday2
        write(12,*)ne,np
        do i=1,np
          write(12, '(i12, 20(1x, e22.12))')i,xnd(i),ynd(i),rstat2d(k,i),time_stat(i)
        enddo !i
        do i=1,ne
          write(12,*)i,i34(i),elnode(1:i34(i),i)
        enddo !i
        close(12)
      enddo !k=1,3

      print*, 'Finished!'

      stop
      end
