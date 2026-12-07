!!<summary>Driver for test_large_counts.sh. Counts the colorings of n
!!positions under the cyclic group C_n (all n rotations) with the
!!color counts given on the command line, and prints the count.
!!Usage: test_large_counts.x c1 c2 ... [noidentity]
!!With 'noidentity' the identity is left out, so the operations are
!!not a group and polya() must stop with an error.</summary>
program test_large_counts
  use classes
  implicit none
  integer, allocatable :: concs(:), group(:,:), poly(:,:,:)
  integer :: nargs, ncolors, n, i, r, first
  character(len=64) :: arg
  logical :: noidentity

  nargs = command_argument_count()
  call get_command_argument(nargs, arg)
  noidentity = (trim(arg) == "noidentity")
  ncolors = nargs
  if (noidentity) ncolors = nargs - 1
  allocate(concs(ncolors))
  do i = 1, ncolors
     call get_command_argument(i, arg)
     read(arg,*) concs(i)
  end do
  n = sum(concs)

  first = 0
  if (noidentity) first = 1
  allocate(group(n-first, n), poly(n-first, n, 2))
  do r = first, n-1
     do i = 1, n
        group(r-first+1, i) = mod(i-1+r, n) + 1
     end do
  end do

  write(*,'(I0)') polya(concs, group, polynomials=poly, decompose=.true.)
end program test_large_counts
