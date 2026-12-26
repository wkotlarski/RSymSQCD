! C binding of the Collier routines used by the Collier backend of the loop functions
! (loop_functions.cpp). All tensor coefficients up to rank 3 are returned at once, in
! Collier's array layout T(n0, n1, ...) (column major). The second array (Collier's
! coefficients of Delta_UV) isn't used: Collier 1.2.10 returns 0 there for DB00(0;0,0),
! whose value is (Delta_IR1 - Delta_UV)/12 (correct for p^2 != 0 and for B0, B1 at 0).
module rsymsqcd_collier
   use COLLIER
   use, intrinsic :: iso_c_binding
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none

   integer, parameter :: rmax = 3

contains

   subroutine rsym_collier_init() bind(C, name='rsym_collier_init')
      ! no output files (empty folder name)
      call Init_cll(4, rmax, "")
      call SetDeltaUV_cll(0d0)
      call SetDeltaIR_cll(0d0, 0d0)
      ! the banner, while the caller has silenced the standard output
      flush(output_unit)
   end subroutine

   subroutine rsym_collier_set_mu2(mu2) bind(C, name='rsym_collier_set_mu2')
      real(C_DOUBLE), value :: mu2
      call SetMuUV2_cll(mu2)
      call SetMuIR2_cll(mu2)
   end subroutine

   subroutine rsym_collier_set_deltas(duv, d1, d2) bind(C, name='rsym_collier_set_deltas')
      real(C_DOUBLE), value :: duv, d1, d2
      call SetDeltaUV_cll(duv)
      call SetDeltaIR_cll(d1, d2)
   end subroutine

   subroutine rsym_collier_a(A, Auv, m02) bind(C, name='rsym_collier_a')
      complex(C_DOUBLE_COMPLEX), intent(out) :: A(0:0), Auv(0:0)
      complex(C_DOUBLE_COMPLEX), intent(in) :: m02
      call A_cll(A, Auv, m02, 0)
   end subroutine

   subroutine rsym_collier_b(B, Buv, p10, m02, m12) bind(C, name='rsym_collier_b')
      complex(C_DOUBLE_COMPLEX), intent(out) :: B(0:rmax/2, 0:rmax), Buv(0:rmax/2, 0:rmax)
      complex(C_DOUBLE_COMPLEX), intent(in) :: p10, m02, m12
      call B_cll(B, Buv, p10, m02, m12, rmax)
   end subroutine

   subroutine rsym_collier_db(DB, DBuv, p10, m02, m12) bind(C, name='rsym_collier_db')
      complex(C_DOUBLE_COMPLEX), intent(out) :: DB(0:1, 0:2), DBuv(0:1, 0:2)
      complex(C_DOUBLE_COMPLEX), intent(in) :: p10, m02, m12
      call DB_cll(DB, DBuv, p10, m02, m12, 2)
   end subroutine

   subroutine rsym_collier_c(C, Cuv, p10, p21, p20, m02, m12, m22) bind(C, name='rsym_collier_c')
      complex(C_DOUBLE_COMPLEX), intent(out) :: C(0:rmax/2, 0:rmax, 0:rmax), Cuv(0:rmax/2, 0:rmax, 0:rmax)
      complex(C_DOUBLE_COMPLEX), intent(in) :: p10, p21, p20, m02, m12, m22
      call C_cll(C, Cuv, p10, p21, p20, m02, m12, m22, rmax)
   end subroutine

   subroutine rsym_collier_d(D, Duv, p10, p21, p32, p30, p20, p31, m02, m12, m22, m32) &
         bind(C, name='rsym_collier_d')
      complex(C_DOUBLE_COMPLEX), intent(out) :: D(0:rmax/2, 0:rmax, 0:rmax, 0:rmax), &
         Duv(0:rmax/2, 0:rmax, 0:rmax, 0:rmax)
      complex(C_DOUBLE_COMPLEX), intent(in) :: p10, p21, p32, p30, p20, p31, m02, m12, m22, m32
      call D_cll(D, Duv, p10, p21, p32, p30, p20, p31, m02, m12, m22, m32, rmax)
   end subroutine

end module
