module dat

use const
implicit none

save
integer :: ndim, totnode, maxfam
real(8) :: space, delta
integer :: n_bforce, n_bdisp

integer, allocatable :: numfam(:), nodefam(:, :)
real(8), allocatable :: coord(:, :), vol(:, :), vol_h(:)
real(8), allocatable :: correction(:, :), bond_dmg(:, :)
real(8), allocatable :: bforce_cond(:, :), bdisp_cond(:, :)
integer, allocatable :: is_force_bound(:, :), is_disp_bound(:, :)
real(8), allocatable :: bforce(:, :), bdisp(:, :)
real(8), allocatable :: pforce(:, :), stress(:, :), strain(:, :)
real(8), allocatable :: disp(:, :), vel(:, :), acc(:, :)
real(8), allocatable :: energy(:), misc(:, :)
character(len=1) :: plane_type

contains
    subroutine init_dat(totnode, maxfam)
        use const
        implicit none
        
        integer totnode, maxfam
        
        allocate(coord(totnode, 3)); coord = 0.0d0;
        allocate(numfam(totnode)); numfam = 0;
        allocate(nodefam(totnode, maxfam)); nodefam = 0;
        allocate(vol(totnode, maxfam)); vol = 0.0d0;
        allocate(vol_h(totnode)); vol_h = 0.0d0;
        allocate(is_force_bound(totnode, 3)); is_force_bound = 0;
        allocate(is_disp_bound(totnode, 3)); is_disp_bound = 0;
        allocate(bforce(totnode, 3)); bforce = 0.0d0;
        allocate(bdisp(totnode, 3)); bdisp = 0.0d0;
        allocate(correction(totnode, maxfam)); correction = 1.0d0;
        allocate(bond_dmg(totnode, maxfam)); bond_dmg = 0.0d0;
        allocate(pforce(totnode, 3)); pforce = 0.0d0;
        allocate(stress(totnode, 6)); stress = 0.0d0;
        allocate(strain(totnode, 6)); strain = 0.0d0;
        allocate(disp(totnode, 3)); disp = 0.0d0;
        allocate(vel(totnode, 3)); vel = 0.0d0;
        allocate(acc(totnode, 3)); acc = 0.0d0;
        allocate(energy(totnode)); energy = 0.0d0;
        allocate(misc(totnode, 6)); misc = 0.0d0
    end subroutine        

end module dat