module output
    
use const
use math
use dat

implicit none
    
contains
    
    subroutine displmesh2vtk(tt, ne, conn)

        implicit none
        integer, intent(in) :: tt, ne
        integer, intent(in) :: conn(:, :)
        integer :: i
        character*20 filename
        write(filename,'(A6,I4.4,A4)') "displ-",tt,".vtk"
        filename = trim(filename)
        open(idispl, file=filename)
        write(idispl, '(A26)') "# vtk DataFile Version 2.0"
        write(idispl, '(A7)')  "# Displ"
        write(idispl, '(A5)')  "ASCII"
        write(idispl, '(A25)') "DATASET UNSTRUCTURED_GRID"
        write(idispl, '(A6,x,I10,x,A6)') "POINTS", totnode, "double"
        do i = 1, totnode
            write(idispl,'(3F9.5)') coord(i,1), coord(i,2), coord(i,3)
        end do
        if (ndim .eq. 2) then
            write(idispl, '(A10,2x,2I10)') "CELLS", ne, 5*ne
        else
            write(idispl, '(A10,2x,2I10)') "CELLS", ne, 9*ne
        end if
        do i = 1, ne
            if (ndim .eq. 2) then
                write(idispl, '(5I10)') 4, conn(i, 1)-1, conn(i, 2)-1, conn(i, 3)-1, conn(i, 4)-1
            else
                write(idispl, '(9I10)') 8, conn(i, 1)-1, conn(i, 2)-1, conn(i, 3)-1, conn(i, 4)-1, &
                                           conn(i, 5)-1, conn(i, 6)-1, conn(i, 7)-1, conn(i, 8)-1
            end if
        end do
        write(idispl, '(A10,2x,I10)') "CELL_TYPES", ne
        do i = 1, ne
            if (ndim .eq. 2) then
                write(idispl, '(I10)') 9
            else
                write(idispl, '(I10)') 12
            end if
        end do
        write(idispl, '(A10,2x,I10)') "POINT_DATA", totnode
        write(idispl, '(A7,2x,A6,2x,A6)') "VECTORS", "U", "double"
        do i = 1, totnode
            write(idispl, '(3E13.5)') disp(i, 1), disp(i, 2), disp(i, 3)
        end do
        close(idispl)
    end subroutine displmesh2vtk

end module output    