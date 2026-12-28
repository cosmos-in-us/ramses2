module smooth_rho_module
contains
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_smooth_rho(pst,ilevel,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size

  integer::ilevel
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_SMOOTH_RHO,pst%iUpper+1,input_size,0,ilevel)
     call r_smooth_rho(pst%pLower,ilevel,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     call smooth_rho(pst%s,ilevel)
  endif

end subroutine r_smooth_rho
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine smooth_rho(s,ilevel)
  use amr_parameters, only: ndim, twotondim
  use ramses_commons, only: ramses_t
  use multigrid_fine_coarse, only: pack_fetch_rho, unpack_fetch_rho
  use nbors_utils
  use cache_commons
  use cache
  implicit none
  type(ramses_t)::s
  integer::ilevel
  !--------------------------------------------------------------------
  ! This routine smooths the source term of the Poisson equation on the
  ! physical scale dr=dr_smooth_pkpc (see the Appendix of Gnedin 2016).
  ! It reads m%rho and writes m%rho_smooth, with dx the cell size:
  !   dx > dr         : rho
  !   dr/2 < dx <= dr : (1-w)*rho + w*rho(parent), with w=log2(dr/dx)
  !   dx <= dr/2      : rho_smooth(parent)
  ! Levels must be processed from coarse to fine. The base level has no
  ! parent cell and is never smoothed.
  !--------------------------------------------------------------------
#ifdef GRAV
  integer::ind,igrid,icellp,igridp
  integer(kind=8),dimension(0:ndim)::hash_key
  real(kind=8)::dx_pkpc,w
  logical::inherit
  type(msg_small_realdp)::dummy_small_realdp

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  ! boxlen_ini is in cMpc/h: convert to ckpc, then to pkpc
  dx_pkpc=g%boxlen_ini*1d5/g%h0/2d0**ilevel*g%aexp

  ! Cells larger than the smoothing scale keep their own density
  if(ilevel==r%levelmin.or.dx_pkpc>r%dr_smooth_pkpc)then
     do igrid=m%head(ilevel),m%tail(ilevel)
        do ind=1,twotondim
           m%rho_smooth(ind,igrid)=m%rho(ind,igrid)
        end do
     end do
     return
  endif

  inherit=2d0*dx_pkpc<=r%dr_smooth_pkpc
  w=log(r%dr_smooth_pkpc/dx_pkpc)/log(2d0)

  if(inherit)then
     call open_cache(mdl, m, pack_size=storage_size(dummy_small_realdp)/32, &
          pack=pack_fetch_rho_smooth, unpack=unpack_fetch_rho_smooth)
  else
     call open_cache(mdl, m, pack_size=storage_size(dummy_small_realdp)/32, &
          pack=pack_fetch_rho, unpack=unpack_fetch_rho)
  endif

  hash_key(0)=ilevel
  do igrid=m%head(ilevel),m%tail(ilevel)
     ! Get parent cell using a read-only cache
     hash_key(1:ndim)=m%grid(igrid)%ckey(1:ndim)
     call get_parent_cell(s,hash_key,igridp,icellp,flush_cache=.false.,fetch_cache=.true.)
     do ind=1,twotondim
        if(inherit)then
           m%rho_smooth(ind,igrid)=m%rho_smooth(icellp,igridp)
        else
           m%rho_smooth(ind,igrid)=(1d0-w)*m%rho(ind,igrid)+w*m%rho(icellp,igridp)
        endif
     end do
  end do

  call close_cache(mdl)

  end associate
#endif

end subroutine smooth_rho
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine pack_fetch_rho_smooth(mesh,igrid,msg_size,msg_array)
  use amr_parameters, only: twotondim
  use amr_commons, only: mesh_t
  use cache_commons, only: msg_small_realdp
  type(mesh_t)::mesh
  integer::igrid
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array

  integer::ind
  type(msg_small_realdp)::msg

#ifdef GRAV
  do ind=1,twotondim
     msg%realdp(ind)=mesh%rho_smooth(ind,igrid)
  end do
#endif

  msg_array=transfer(msg,msg_array)

end subroutine pack_fetch_rho_smooth
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine unpack_fetch_rho_smooth(mesh,igrid,msg_size,msg_array,hash_key)
  use amr_parameters, only: ndim, twotondim
  use amr_commons, only: mesh_t
  use cache_commons, only: msg_small_realdp
  type(mesh_t)::mesh
  integer::igrid
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array
  integer(kind=8),dimension(0:ndim)::hash_key

  integer::ind
  type(msg_small_realdp)::msg

  mesh%grid(igrid)%lev=hash_key(0)
  mesh%grid(igrid)%ckey(1:ndim)=hash_key(1:ndim)
  msg=transfer(msg_array,msg)

#ifdef GRAV
  do ind=1,twotondim
     mesh%rho_smooth(ind,igrid)=msg%realdp(ind)
  end do
#endif

end subroutine unpack_fetch_rho_smooth
end module smooth_rho_module
