module math

use const
implicit none

contains

function trace(a) result(b)

implicit none
real(8), intent(in) :: a(:,:)
real(8) :: b

integer :: i

b = 0.d0
do i = 1, ubound(a,1)
  b = b + a(i,i)
end do

end function trace

function norm(a) result(b)

implicit none
real(8), intent(in) :: a(:)
real(8) :: b
b = sqrt(dot_product(a,a))

end function norm

function tensor_product(a,b) result(c)
!--------------------------------------------------------------------
! Purpose: Return the tensor product of two double precision
!          3 dimensional vectors
! by Houfu Fan, 4.18.2013
!--------------------------------------------------------------------
implicit none
real(8), intent(in) :: a(:), b(:)
real(8) :: c(ubound(a,1),ubound(b,1))
integer :: i, j, ma, mb

ma = ubound(a,1); mb = ubound(b,1)
do i = 1, ma
  do j = 1, mb
    c(i,j) = a(i)*b(j)
  end do
end do

end function tensor_product

function cross_product(a,b) result(c)
!--------------------------------------------------------------------
! Purpose: Return the cross product of two double precision
!          3 dimensional vectors
! by Houfu Fan, 4.18.2013
!--------------------------------------------------------------------
implicit none
real(8), intent(in) :: a(3), b(3)
real(8) :: c(3)
integer :: i, j

c(1) = a(2)*b(3) - a(3)*b(2)
c(2) = a(3)*b(1) - a(1)*b(3)
c(3) = a(1)*b(2) - a(2)*b(1)

end function cross_product

function normalize(a) result(b)

implicit none
real(8), intent(in) :: a(:)
real(8) :: b(ubound(a,1))
real(8) :: s

s = sqrt(dot_product(a,a))
b = a/s
 
end function normalize

function inverse(a) result(b)
!
! this subroutine inverts a small square matrix a to b.
!
implicit none
real(8), intent(in) :: a(:,:)
real(8) :: b(ubound(a, 1), ubound(a, 2))
real(8) :: det, j11, j12, j13, j21, j22, j23, j31, j32, j33, con
integer :: ndim, i, k
ndim=ubound(a, 1)
if (ndim == 2)then
  det = a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)
  b(1, 1) = a(2, 2)
  b(2, 2) = a(1, 1)
  b(1, 2) = -a(1, 2)
  b(2, 1) = -a(2, 1)
  b = b/det
else if (ndim == 3)then
  det = a(1, 1)*(a(2, 2) * a(3, 3) - a(3, 2) * a(2, 3))
  det = det - a(1, 2)*(a(2, 1) * a(3, 3) - a(3, 1) * a(2, 3))
  det = det + a(1, 3)*(a(2, 1) * a(3, 2) - a(3, 1) * a(2, 2))
  j11 = a(2, 2) * a(3, 3) - a(3, 2) * a(2, 3)
  j21 = -a(2, 1) * a(3, 3) + a(3, 1) * a(2, 3)
  j31 = a(2, 1) * a(3, 2) - a(3, 1) * a(2, 2)
  j12 = -a(1, 2) * a(3, 3) + a(3, 2) * a(1, 3)
  j22 = a(1, 1) * a(3, 3) - a(3, 1) * a(1, 3)
  j32 = -a(1, 1) * a(3, 2) + a(3, 1) * a(1, 2)
  j13 = a(1, 2) * a(2, 3) - a(2, 2) * a(1, 3)
  j23 = -a(1, 1) * a(2, 3) + a(2, 1) * a(1, 3)
  j33 = a(1, 1) * a(2, 2) - a(2, 1) * a(1, 2)
  b(1, 1) = j11
  b(1, 2) = j12
  b(1, 3) = j13
  b(2, 1) = j21
  b(2, 2) = j22
  b(2, 3) = j23
  b(3, 1) = j31
  b(3, 2) = j32
  b(3, 3) = j33
  b = b/det
else
  b = a
  do k = 1, ndim
    con = b(k, k)
    b(k, k) = 1.0
    b(k,:) = b(k,:)/con
    do i = 1, ndim
      if (i /= k)then
          con = b(i, k)
          b(i, k) = 0.0
          b(i,:) = b(i,:) - b(k,:) * con
      end if
    end do
  end do
end if

end function inverse

function determinant(a) result(b)
!--------------------------------------------------------------------
! This function returns the determinant
! of a matrix a, 3x3 or 2x2
!--------------------------------------------------------------------

implicit none

real(8), intent(in) :: a(:,:)
real(8) :: b
integer :: ndim

ndim = ubound(a, 1)
if (ndim == 2) then
    b = a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)
elseif (ndim == 3) then
    b = a(1, 1)*(a(2, 2) * a(3, 3) - a(3, 2) * a(2, 3))
    b = b - a(1, 2)*(a(2, 1) * a(3, 3) - a(3, 1) * a(2, 3))
    b = b + a(1, 3)*(a(2, 1) * a(3, 2) - a(3, 1) * a(2, 2))
else
    write(*, *) 'Warning, matrix dimension not acceptable in determinant, exit!'
    pause; stop
end if

end function determinant


function add(a, b) result(c)

implicit none

real(8), intent(in) :: a(:,:), b(:,:)
real(8) :: c(ubound(a, 1), ubound(a, 2))
integer :: ia, ja, ib, jb, i, j

ia = ubound(a, 1); ja = ubound(a, 2)
ib = ubound(b, 1); jb = ubound(b, 2)

if (ia /= ib .or. ja /= jb) then
    write(*, *) 'Matrix dimension not conform in add, exit!'
    pause; stop
end if

do i =  1, ia
    do j = 1, ja
        c(i, j) = a(i, j) + b(i, j)
    end do
end do

end function add

function matrixmul(a, b) result(c)

implicit none

real(8), intent(in) :: a(:,:), b(:,:)
real(8) :: c(ubound(a, 1), ubound(a, 2))
integer :: ia, ja, ib, jb, i, j, k

ia = ubound(a, 1); ja = ubound(a, 2)
ib = ubound(b, 1); jb = ubound(b, 2)

if (ja /= ib) then
    write(*, *) 'Matrix dimension not conform in matrixmul, exit!'
    pause; stop
end if

c = 0.d0
do i = 1, ia
  do j = 1, jb
    do k = 1, ja
      c(i,j) = c(i,j) + a(i,k)*b(k,j)
    end do
  end do
end do

end function matrixmul

function voigt2vec(mat, numel) result(vec)
! This function is to convert a matrix (either symmetric or non-symmetric)
! to a vector according to voigt notation or the opposite way
! Note that the matrix here should be in size of 3x3,
! while the vector here can be in size of 1x6 or 1x9
implicit none

! voigt notation
! 1->(1, 1), 2->(2, 2), 3->(3, 3)
! 4->(2, 3), 5->(1, 3), 6->(1, 2)
integer, dimension(3,3) :: map1 = reshape([1, 6, 5, &
                                           6, 2, 4, &
                                           5, 4, 3], [3, 3])
! asymmetric notation
! 1->(1, 1), 2->(2, 2), 3->(3, 3)
! 4->(2, 3), 5->(1, 3), 6->(1, 2)
! 7->(3, 2), 8->(3, 1), 9->(2, 1)
integer, dimension(3,3) :: map2 = reshape([1, 9, 8, &
                                           6, 2, 7, &
                                           5, 4, 3], [3, 3])

real(8) :: mat(3, 3)
real(8), allocatable :: vec(:)
integer :: ii, jj, idx, numel

allocate(vec(numel)); vec = 0.0d0
do ii = 1, 3
    do jj = 1, 3
        if (numel .eq. 6) then
            idx = map1(ii, jj)
        elseif (numel .eq. 9) then
            idx = map2(ii, jj)
        else
            write(*,*) "Error: using voigt2vec() incorrectly"
            pause; stop
        end if
        vec(idx) = mat(ii, jj)
    end do
end do
end function voigt2vec

function voigt2mat(vec) result(mat)
! This function is to convert a vector to a matrix 
! (either symmetric or non-symmetric) according to voigt notation or the opposite way
! Note that the matrix here should be in size of 3x3,
! while the vector here can be in size of 1x6 or 1x9
implicit none

! voigt notation
! 1->(1, 1), 2->(2, 2), 3->(3, 3)
! 4->(2, 3), 5->(1, 3), 6->(1, 2)
integer, dimension(3,3) :: map1 = reshape([1, 6, 5, &
                                           6, 2, 4, &
                                           5, 4, 3], [3, 3])
! asymmetric notation
! 1->(1, 1), 2->(2, 2), 3->(3, 3)
! 4->(2, 3), 5->(1, 3), 6->(1, 2)
! 7->(3, 2), 8->(3, 1), 9->(2, 1)
integer, dimension(3,3) :: map2 = reshape([1, 9, 8, &
                                           6, 2, 7, &
                                           5, 4, 3], [3, 3])

real(8), intent(in) :: vec(:)
real(8) :: mat(3, 3)
character :: tag(4), tag_symm(4), tag_none(4)
integer :: ii, jj, idx, numel

numel = size(vec, 1)

mat = 0.0d0
do ii = 1, 3
    do jj = 1, 3
        if (numel .eq. 6) then
            idx = map1(ii, jj)
        elseif (numel .eq. 9) then
            idx = map2(ii, jj)
        else
            write(*,*) "Error: using voigt2vec() incorrectly"
            pause; stop
        end if
        mat(ii, jj) = vec(idx)
    end do
end do
end function voigt2mat

subroutine invert(a,nmax,ndm)
!--------------------------------------------------------------------
! Purpose: Invert small square matrix
! 
! Inputs:
!    a(ndm,*) - Matrix to be inverted
!    nmax     - Size of upper submatrix to invert
!    ndm      - Dimension of array
! 
! Outputs:
!    a(ndm,*) - Submatrix replaces original terms, others not
!               changed
!--------------------------------------------------------------------
implicit  none

integer ::   i,j,n,ndm,nmax
real(8) ::   d, a(:,:)

do n = 1,nmax
  if(a(n,n).ne.0.0d0) then
    d = 1.d0/a(n,n)
    do j = 1,nmax
      a(n,j) = -a(n,j)*d
    end do

    do i = 1,nmax
      if(n.ne.i) then
        do j = 1,nmax
          if(n.ne.j) a(i,j) = a(i,j) + a(i,n)*a(n,j)
        end do
      endif
      a(i,n) = a(i,n)*d
    end do
    a(n,n) = d
  else
    write(*,*) ' *WARNING* Zero pivot in INVERT'
    pause
  endif
end do

return
end subroutine invert

subroutine Jacobi(a,x,abserr,n)
  !===========================================================
  ! Evaluate eigenvalues and eigenvectors
  ! of a real symmetric matrix a(n,n): a*x = lambda*x 
  ! method: Jacoby method for symmetric matrices 
  ! Alex G. (December 2009)
  !-----------------------------------------------------------
  ! input ...
  ! a(n,n) - array of coefficients for matrix A
  ! n      - number of equations
  ! abserr - abs tolerance [sum of (off-diagonal elements)^2]
  ! output ...
  ! a(i,i) - eigenvalues
  ! x(i,j) - eigenvectors
  ! comments ...
  !===========================================================
  implicit none
  integer :: i, j, k, n, niter
  real(8) :: a(3,3),x(3,3)
  real(8) :: abserr, b2, bar
  real(8) :: beta, coeff, c, s, cs, sc
  
  ! initialize x(i,j)=0, x(i,i)=1
  ! *** the array operation x=0.0 is specific for Fortran 90/95
  x = 0.0
  do i=1,n
    x(i,i) = 1.0
  end do
  
  ! find the sum of all off-diagonal elements (squared)
  b2 = 0.0
  do i=1,n
    do j=1,n
      if (i.ne.j) b2 = b2 + a(i,j)**2
    end do
  end do
  
  if (b2 <= abserr) return
  
  ! average for off-diagonal elements /2
  bar = 0.5*b2/float(n*n)
  niter = 0
  do while (b2.gt.abserr)
    niter = niter + 1
    ! write(*, *) niter
    do i=1,n-1
      do j=i+1,n
        if (a(j,i)**2 <= bar) cycle  ! do not touch small elements
        b2 = b2 - 2.0*a(j,i)**2
        bar = 0.5*b2/float(n*n)
  ! calculate coefficient c and s for Givens matrix
        beta = (a(j,j)-a(i,i))/(2.0*a(j,i))
        coeff = 0.5*beta/sqrt(1.0+beta**2)
        s = sqrt(max(0.5+coeff,0.0))
        c = sqrt(max(0.5-coeff,0.0))
  ! recalculate rows i and j
        do k=1,n
          cs =  c*a(i,k)+s*a(j,k)
          sc = -s*a(i,k)+c*a(j,k)
          a(i,k) = cs
          a(j,k) = sc
        end do
  ! new matrix a_{k+1} from a_{k}, and eigenvectors 
        do k=1,n
          cs =  c*a(k,i)+s*a(k,j)
          sc = -s*a(k,i)+c*a(k,j)
          a(k,i) = cs
          a(k,j) = sc
          cs =  c*x(k,i)+s*x(k,j)
          sc = -s*x(k,i)+c*x(k,j)
          x(k,i) = cs
          x(k,j) = sc
        end do
      end do
    end do
  end do
  return
end subroutine Jacobi

subroutine calc_Svm(Smat, Svm)
        
  implicit none
  real(8), intent(in) :: Smat(3, 3)
  real(8), intent(out) :: Svm

  Svm =   (Smat(1, 1) - Smat(2, 2))**2 + &
          (Smat(2, 2) - Smat(3, 3))**2 + &
          (Smat(3, 3) - Smat(1, 1))**2 + &
          6.0d0 * (Smat(1, 2)**2 + Smat(2, 3)**2 + Smat(3, 1)**2)
  Svm = dsqrt(0.5d0 * Svm)
end subroutine calc_Svm

end module math