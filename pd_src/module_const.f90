module const

implicit none

integer, parameter :: icheck  = 21
integer, parameter :: ipforce = 22
integer, parameter :: istress = 23
integer, parameter :: istrain = 24
integer, parameter :: ienergy = 25
integer, parameter :: ineigh  = 26
integer, parameter :: idispl  = 27
integer, parameter :: imisc   = 28
integer, parameter :: ispec   = 29

integer, parameter :: maxnode = 20000000
!integer, parameter :: maxfam = 1000

real(8), parameter :: pi = 3.14159265359d0
real(8), parameter :: r2 = 1.41421356237d0
real(8), parameter :: r3 = 1.73205080757d0
real(8), parameter :: eps_val = 1.0d-20
real(8), parameter :: max_val = 1.0d20
end module const