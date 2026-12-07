!!<summary>AUTHORS: Conrad W. Rosenbrock, Wiley S. Morgan (October 2014)
!! Classes to support the calculation of coefficients for specific terms in a product
!! of multinomials. Construct a product class by specifying the exponent and target term
!! and then add multinomials using the Product instance's append(). The coefficient is
!! then available from the coeff().
!!</summary>
MODULE classes
use itertools
IMPLICIT NONE
public polya, lint

  !!<summary>Big integer for the counts: 128-bit (-10^38..10^38) where
  !!the compiler supports it, otherwise 64-bit (-10^18..10^18). Every
  !!multiplication and addition in the count is checked against
  !!huge(), so a count too large for this kind stops with an error
  !!instead of returning a wrong number.</summary>
  integer, parameter:: lint=merge(selected_int_kind(38), selected_int_kind(18), selected_int_kind(38) > 0)
  !!<summary>Represents an exponent-limited sequence with a single
  !!root. Here, sequence represents a sequence of integer values k_1,
  !!k_2...k_j that are the exponents of a single term in a
  !!multinomial.  The root of the sequence is one of the k_i; its
  !!children become sets of sequences including variables to the right
  !!of i</summary>
  type, public :: Sequence
     !!<member name="root">The exponent of the variable to the left in
     !!the multinomial term.</member>
     !!<member name="parent">A Sequence instance for the variable to
     !!the *left* of this one (i.e. has index i-1).</member>
     !!<member name="varcount">The number of variables in the
     !!multinomial (also length of targets).</member>
     !!<member name="kids"></member>
     !!<member name="used">The sum of exponents to the left of this
     !!variable sequence.</member>
     !!<member name="kidcount">The number of child sequences to the
     !!right of this sequence.</member>
     integer :: root, used, varcount, kidcount
     class(Sequence), pointer :: parent => null()
     class(Sequence), pointer :: kids(:)
     contains
       procedure, public :: initialize => sequence_initialize
       procedure, public :: expand
       procedure, public :: finalize => sequence_finalize
  end type Sequence

  !!<summary>Represents a multinomial expansion.</summary>
  type Multinomial 
     !!<member name="pawer">the powers on each of the *unexpanded*
     !!variables in the multinomial; of the form (x^2+y^2+z^2) =>
     !!2. No support is provided for coefficients on the variables
     !!inside the brackets (only Polya implementation).</member>
     !!<member name="exponent">the exponent of the entire
     !!multinomial.</member>
     !!<member name="powersum">The maximum allowed exponent on any
     !!term in the expansion.</member>
     !!<member name="possible_powers">The list of possible exponents a
     !!single variable can have in any of the terms in the
     !!expansion.</member>
     !!<member name="arrowings">A 1D array of logicals that indicates
     !!where the arrows are in the concentration list.</member>
     logical, allocatable :: arrowings(:)
     integer, allocatable :: power
     integer :: exponent, powersum, coeff
     integer, allocatable :: possible_powers(:)
     contains
       procedure, public :: initialize => multinomial_initialize
       procedure, public :: nchoosekm
  end type Multinomial

  !!<summary>Represents a product of multinomials for which only a
  !!single term is interesting.</summary>
  type Product
     !!<member name="coefficient">The scalar integer multiplying this
     !!product of multinomials.</member>
     !!<member name="targets">a list of exponents for the only
     !!interesting term in the product. The list is in the order that
     !!the variables appear in each multinomial.</member>
     !!<member name="multinoms">An array containing the
     !!multinomials.</member>
     !!<member name="multinom_rd">A 2D array of the r-cycle and
     !!degeneracy values that define each multinomial.</member>
     !!<member name="arrowings">A 1D array of logicals that indicates
     !!where the arrows are in the concentration list.</member>
     logical, allocatable :: arrowings(:)
     integer :: coefficient
     integer, allocatable :: targets(:)
     class(Multinomial), allocatable :: multinoms(:)
     integer, allocatable :: multinom_rd(:,:)
     contains
       procedure, public :: initialize => product_initialize
       procedure, public :: coeff 
       procedure, public :: sum_sequence
  end type Product

contains
  !!<summary>Returns a*b, or stops with an error if the product does
  !!not fit in integer(lint).</summary>
  function checked_mul(a, b)
    integer(lint) :: checked_mul
    integer(lint), intent(in) :: a, b

    if (a /= 0 .and. b /= 0) then
       if (abs(a) > huge(a)/abs(b)) then
          error stop "Error, integer overflow in polya: the count is too large for integer(lint)."
       end if
    end if
    checked_mul = a*b
  end function checked_mul

  !!<summary>Returns a+b, or stops with an error if the sum does not
  !!fit in integer(lint).</summary>
  function checked_add(a, b)
    integer(lint) :: checked_add
    integer(lint), intent(in) :: a, b

    if ((b > 0 .and. a > huge(a)-b) .or. (b < 0 .and. a < -huge(a)-b)) then
       error stop "Error, integer overflow in polya: the count is too large for integer(lint)."
    end if
    checked_add = a + b
  end function checked_add

  !!<summary>Returns a**k for k >= 0, or stops with an error if the
  !!power does not fit in integer(lint).</summary>
  function checked_pow(a, k)
    integer(lint) :: checked_pow
    integer(lint), intent(in) :: a
    integer, intent(in) :: k
    integer :: i

    checked_pow = 1
    do i = 1, k
       checked_pow = checked_mul(checked_pow, a)
    end do
  end function checked_pow

  !!<summary>Initializes a sequence collector for a variable. 'Term'
  !!refers to a product of variables like x^i.y^j.z^k, then x has
  !!index 0, y has 1, etc.</summary>
  !!<parameter name="root" regular="true">The exponent of the variable
  !!to the left in the multinomial term.</parameter>
  !!<parameter name="possibles" regular="true">A list of possible
  !!values for each variable in the multinomial.</parameter>
  !!<parameter name="depth" regular="true">The index of the variable
  !!being sequenced in the term. Should be set to \emph{2} for the top
  !!level.</parameter>
  !!<parameter name="powersum" regular="true">The maximum value that
  !!the sum of exponents in the sequence is allowed to
  !!have.</parameter>
  !!<parameter name="targets" regular="true">An array of the target
  !!exponents on each variable.</parameter>
  !!<parameter name="parent">A Sequence instance for the variable to
  !!the *left* of this one (i.e. has index i-1).</parameter>
  recursive subroutine sequence_initialize(this, root, possibles, depth, powersum, targets, parent)
    class(Sequence) :: this
    integer, intent(in) :: powersum, root, depth
    integer, allocatable, intent(in) :: targets(:)
    integer, intent(in) :: possibles(:)
    class(Sequence), target, optional :: parent
    
    !!<local name="kidroots">An array of the exponents af the
    !!children, ie the possibles-root that still meet the
    !!conditions</local>
    !!<local name="kidcount">The number of kids that each depth has to
    !!its right.</local>
    !!<local name="p">Temporary variable for analyzing each possible
    !!exponent for the variable at the current depth.</local>
    integer, allocatable :: kidroots(:)
    integer :: i, p, kidcount

    this%root = root
    if (present(parent)) then
       this%parent => parent
       this%used = this%root + this%parent%used
    else
       this%used = this%root
    end if

    this%varcount = size(targets, 1)
    allocate(kidroots(size(possibles, 1)))
    !We only keep recursively defining sequences until we run out of variables in
    !the term. Possibles is a list of possible exponents for each variable in the
    !term and has the same number of items as variables in the term.
    if (depth .le. this%varcount) then
       !Filter the possible values for the variable being considered based on the
       !exponent of the multinomial. When multinomials are expanded, the sum of
       !the exponents in any term must be less than the exponent on the multinomial
       !times the maximum power of any of its (unexpanded) terms.
       !We find all the possible values for this variable by ensuring that:
       !1) it's exponent is compatible with the exponents of all variables to the left of it.
       !2) the exponent we are suggesting is in the list of possible values for the variable.
       !3) the exponent remains positive.
       kidcount = 0
       do i = 1, size(possibles,1)
          p = possibles(i)
          if (p-root >= 0) then
             if ((p-root <= targets(depth)) .and. &
                  (abs(p-root) <= powersum-this%used) .and. (mod(abs(p-this%used), possibles(2)) .eq. 0)) then
                kidcount = kidcount+1
                kidroots(kidcount) = p-root
             end if
          end if
       end do
       allocate(this%kids(kidcount))
 
       !Construct possible exponents for the variable to the right of this one based on the
       !possible choices we just calculated. This gets done recursively until we have a tree
       !of possible exponent values for the variables from left to right.
       this%kidcount = 0
       do i = 1, kidcount
          call this%kids(i)%initialize(kidroots(i), possibles, depth+1, powersum, targets, this)
          this%kidcount = this%kidcount + this%kids(i)%kidcount
       end do

       if (this%kidcount .eq. 0) this%kidcount = kidcount
    else 
       this%kids => null()
       this%kidcount = 0
    end if
  end subroutine sequence_initialize
  
  !!<summary>Cleans up the local variables so that
  !!@CREF[this.initialize()] can be called on the *same* instance that
  !!is already allocated.</summary>
  subroutine sequence_finalize(this)
    class(Sequence) :: this
    if (associated(this%kids)) then
       deallocate(this%kids)
    end if
  end subroutine sequence_finalize

  !!<summary>Recursively generates a list of all relevant sequences
  !!for this multinomial term.</summary>
  !!<parameter name="sequences" regular="true">The result of the
  !!expansion; is allocated within this routine. Returns an array with
  !!dimensions (sum(allkids), varcount).</parameter>
  !!<parameter name="pstart" regular="true">The row in 'sequences' to
  !!start filling in during the current recursion. Should be 1 for the
  !!top level.</parameter>
  !!<parameter name="varindex" regular="true">The index of the
  !!variable in the polynomials. Should be 1 for the top
  !!level.</parameter>
  recursive subroutine expand(this, sequences, pstart, varindex)
    class(Sequence) :: this 
    integer, intent(inout), allocatable :: sequences(:,:)
    integer, intent(in) :: pstart, varindex

    !!<local name="j,k">Iterators for the current sequences kids and
    !!the kids' variables respectively during this level of
    !!expansion.</local>
    !!<local name="cursor">Points to the current row in the
    !!'sequences' result that is having its value updated.</local>
    !!<local name="start">Updatable copy of the 'pstart'
    !!parameter.</local>
    integer :: j, k, cursor
    integer :: start

    !Iterate through the child sequences and add their variable root values if
    !the total sequence sums to the target.
    cursor = pstart
    start = pstart
    if (.not. allocated(sequences)) then
       !Sometimes we end up with a sequence that has no kids ever; for example when
       !the first variable is assigned the maximum exponent (equal to powersum). Then
       !we just want to return a single sequence with all other variables set to zero.
       if (this%kidcount .eq. 0) then
          allocate(sequences(1, this%varcount))
       else
          allocate(sequences(this%kidcount, this%varcount))
       end if
       sequences = 0
    end if

    if (associated(this%kids)) then
       !During the initializer, if there are no kids, the kids array could still be initialized
       !to have size zero; this handles that case and sets the first variable in the sequence to
       !have the root. See the comment above for static allocation of sequences(1, ...)
       if (size(this%kids, 1) .eq. 0) then
          sequences(cursor, varindex) = this%root
       else
           do j = 1, size(this%kids,1)
              !Here is where the recursion happens; we add the sequence of this variable's
              !children to the right of this root.
              call this%kids(j)%expand(sequences, cursor, varindex+1)
              cursor = cursor + this%kids(j)%kidcount
              if (varindex .eq. this%varcount-1) cursor = cursor+1
              do k = start, cursor-1
                 sequences(k,varindex) = this%root
              end do
              start = cursor
           end do
        end if
    else
       sequences(cursor,varindex) = this%root
    end if
  end subroutine expand

  !!<summary>Initializes the empty product of multinomials.</summary>
  !!<parameter name="coefficient" regular="true">The coefficient
  !!multiplying the product of multinomial.</parameter>
  !!<parameter name="targets" regular="true">An array of specific
  !!exponents on the variables that will contribute to the number of
  !!unique colorings.</parameter>
  !!<parameter name="multinomials" regular="true">A mx2 array defining
  !!the power and exponent of each multinomial in the product. Each
  !!row is a multinomial definition. DEALLOCATES this
  !!variable.</parameter>
  !!<parameter name="arrowings" regular="true">A 1D array of logicals
  !!that indicates where the arrows are in the concentrations
  !!list.</parameter>
  subroutine product_initialize(this, coefficient, targets, multinomials, arrowings)
    class(Product) :: this
    integer, intent(in) :: coefficient
    integer, allocatable, intent(in) :: targets(:)
    integer, allocatable, intent(inout) :: multinomials(:,:)
    logical, intent(in) :: arrowings(:)
    
    integer :: i

    if (.not. allocated(this%arrowings)) allocate(this%arrowings(size(arrowings)))
    this%arrowings = arrowings
    this%coefficient = coefficient
    if (.not. allocated(this%targets)) allocate(this%targets(size(targets)))
    this%targets = targets
    allocate(this%multinoms(size(multinomials,1)))
    do i=1, size(multinomials,1)
       call this%multinoms(i)%initialize(multinomials(i,1), multinomials(i,2),&
            multinomials(i,3),arrowings)
    end do
    !Change the multinomial array to be embedded inside of the product class.
    call move_alloc(multinomials, this%multinom_rd)
  end subroutine product_initialize

  !!<summary>Returns the coefficient of the term with the target
  !!exponents if all the multinomials in the product were expanded and
  !!had their terms collected.</summary>
  integer(lint) function coeff(this)
    class(Product), intent(in) :: this

    !!<local name="possibles">
    !!  <dimension index="1">Multinomials in the product.</dimension>
    !!  <dimension index="2">Possible exponents for each of the
    !!  variables in the multinomial.</dimension>
    !!  <summary>2D array of possible exponents.</summary>
    !!</local>
    !!<local name="mnseq">An array of possible sequences for each
    !!multinomial. The 'mnseq' index runs over the multinomials in the
    !!product. The 2D ragged-array in the instance has sequences as
    !!rows and possible variable exponents as columns.</local>
    !!<parameter name="varseq">The algorithm first looks at possible
    !!combinations of exponents on the *first* variable. We then need
    !!to construct possible sequences for the remaining variables in
    !!each multinomial. This variable is a temporary Sequence()
    !!instance for a single multinomial which generates an expanded
    !!list of possible sequences for that multinomial. It gets cleaned
    !!up after each multinomial.</parameter>
    class(vararray), allocatable :: possibles(:)
    class(vararray2d), allocatable, target :: mnseq(:)
    class(Sequence), pointer :: varseq

    integer :: i, j
    !!<local name="seq0">Array of possible exponents on the *first*
    !!variable only. Each row is a possible set of exponents; each
    !!column has the exponent on the *first* variable for each
    !!multinomial in the product; i.e. there are size(this%multinoms)
    !!columns.</local>
    !!<local name="expandedseq">Array of possible variable exponents
    !!for a *single* multinomial in the product. Rows are possible
    !!sequences of exponents; columns have the exponent for each
    !!variable in the polynomial; i.e. there are size(this%targets)
    !!columns.</local>
    !!<local name="seq">Represents a single row in the 'seq0' array,
    !!which gets dealt with one at a time.</local>
    integer, allocatable :: seq0(:,:), expandedseq(:,:)
    integer :: seq(size(this%multinoms, 1))

    integer :: n_arrows
    integer, allocatable :: arrow_conc(:)

    allocate(possibles(size(this%multinoms,1)))
    allocate(mnseq(size(this%multinoms, 1)))

    !If this is an isolated multinomial, we only need to check the
    !coefficient of the target term.
    if (size(this%multinoms,1) == 1) then
       if (all(this%multinoms(1)%power-this%targets .gt. 0)) then
          coeff = 0          
       else
          ! If there are no arrows in the system then we don't need to
          ! change the calculation
          if (all(this%arrowings .eqv. .False.)) then
             coeff = checked_mul(this%multinoms(1)%nchoosekm(this%targets), int(this%coefficient, lint))
          else
          ! If there are arrows then we need to multiply the coeff by
          ! a factor related to the concentration of the arrows.
             n_arrows = count(this%arrowings .eqv. .true.,1)
             allocate(arrow_conc(n_arrows))
             j = 1
             do i = (size(this%targets)-n_arrows + 1), size(this%targets)
                arrow_conc(j) = this%targets(i)
                j = j +1
             end do
             coeff = checked_mul(this%multinoms(1)%nchoosekm(this%targets), int(this%coefficient, lint))
             do i = 1, size(arrow_conc)
                coeff = checked_mul(coeff, checked_pow(int(this%multinoms(1)%coeff, lint), arrow_conc(i)))
             end do
          end if
       end if           
    end if
    ! Deallocate arrow_conc since it is no longer needed.
    if (allocated(arrow_conc)) then 
       deallocate(arrow_conc)
    end if
    !Get a list of the possible exponents for each variable in each of the multinomials.
    !We start with the first variable and choose only those combinations of exponents
    !across *all* the multinomials that give the correct target exponent for that variable.
    do i = 1, size(this%multinoms,1)
       call possibles(i)%init(this%multinoms(i)%possible_powers)
    end do
    call cproduct(possibles, seq0)
    !Next, we construct Sequence instances for each of the first variable compatible
    !possibilities and follow them through to the other variables.
    coeff = 0
    allocate(varseq)
    do i = 1, size(seq0,1)
       !Each sequence calculated from the first variable has an entry for each multinomial
       !in this product. The Sequence instances construct smart sequences for the remaining
       !variables in each multinomial separately.
       seq = seq0(i,:)
       do j = 1, size(seq,1)
          call varseq%initialize(seq(j), possibles(j)%items, 2, this%multinoms(j)%powersum,&
               this%targets)
          call varseq%expand(expandedseq, 1, 1)
          call mnseq(j)%init(expandedseq, alloc=.true.)
          !Clean up the varsequence and expanded sequence variable.
          call varseq%finalize()
          deallocate(expandedseq)
       end do

       coeff = checked_add(coeff, this%sum_sequence(mnseq))
       do j = 1, size(seq,1)    
          call mnseq(j)%finalize()
       end do
    end do
    coeff = checked_mul(coeff, int(this%coefficient, lint))
  end function coeff

  !!<summary>Sums all the possible combinations of relevant sequences
  !!based of the variable sequence lists specified.</summary>
  !!<parameter name="mnseq">a list of possible variable sequences in
  !!each multinomial (one for each multinomial) that might contribute
  !!to the correct target variable.</parameter>
  integer(lint) function sum_sequence(this, mnseq)
    class(Product), intent(in) :: this
    class(vararray2d), intent(in) :: mnseq(size(this%multinoms,1))

    !!<local name="passin">Array of sequence sets (one for each
    !!multinomial) that will have their cartesian product
    !!taken.</local>
    class(vararray), allocatable :: passin(:)
    
    integer :: i, j, z
    !!<local name="seqprod">Temporary variable for computing the
    !!product over adjacent term coefficients.</local>
    !!<local name="allseqs">Cartesian product of the possible
    !!sequences from each multinomial in the product.</local>
    !!<local name="seqlj">Re-constructed S_lj for a single result in
    !!'allseqs' using the sequences from 'mnseq'.</local>
    !!<local name="expsum">Temporary sum of the exponents across all
    !!adjacent sequences in the product (per variable).</local>
    !!<local name="irange">Temporary range from 1..len(mnesq) for
    !!constructing the cartesian product.</local>
    integer(lint) :: seqprod
    integer, allocatable :: allseqs(:,:)
    integer :: seqlj(size(this%multinoms, 1), size(this%targets, 1)), expsum(size(this%targets, 1))
    integer, allocatable :: irange(:)

    sum_sequence = 0
    allocate(passin(size(mnseq,1)))
    !We could speed this up by keeping the ranges between loop
    !iterations; if a two of the mnsequences have the same number of
    !elements, we could re-use the range. For now its not worth the
    !extra complexity.
    do i=1, size(this%multinoms,1)
       allocate(irange(mnseq(i)%length))
       irange = (/( j, j=1, mnseq(i)%length, 1 )/)
       call passin(i)%init(irange,alloc=.true.)
       deallocate(irange)
    end do

    call cproduct(passin, allseqs)
    !Each row in allseqs now has a list of integer *indices* from
    !mnseq that need to be used for the coefficient calculations.
    do i = 1, size(allseqs, 1)
       !First we loop over the multinomials and extract the sequence
       !corresponding to the index determined by allseqs.
       do j = 1, size(this%multinoms, 1)
          seqlj(j,:) = mnseq(j)%items(allseqs(i,j),:)
       end do
       !Now that we have the sequences, we sum them up one variable at
       !a time to make sure that they produce the correct target term.
       do j=1, size(this%targets, 1)
          expsum(j) = sum(seqlj(:,j))
       end do
       if (all(expsum .eq. this%targets)) then
          seqprod = 1
          do z = 1, size(seqlj, 1)
             seqprod = checked_mul(seqprod, this%multinoms(z)%nchoosekm(seqlj(z,:)))
          end do
          sum_sequence = checked_add(sum_sequence, seqprod)
       end if
    end do
  end function sum_sequence

  !!<summary>Sets up the multinomial.</summary>
  !!<parameter name="power">The value of r for the r-cycle. Also the
  !!power on each of the variables in the multinomial.</parameter>
  !!<parameter name="exponent">The exponent that the entire
  !!multinomial is raised to.</parameter>
  !!<parameter name="coeff" regular="true">The coefficient on the
  !!arrowed variable.</parameter>
  !!<parameter name="arrowings" regular="true">An array that indicates
  !!which elements have arrows an them.</parameter>
  subroutine multinomial_initialize(this, power, exponent, coeff, arrowings)
    class(Multinomial) :: this
    integer, intent(in) :: exponent, power, coeff
    integer :: j
    logical, intent(in) :: arrowings(:)

    this%coeff = coeff
    if (.not. allocated(this%arrowings)) allocate(this%arrowings(size(arrowings)))
    this%arrowings = arrowings
    if (.not. allocated(this%power)) allocate(this%power)
    this%power = power
    this%exponent = exponent
    this%powersum = power*exponent
    if (.not. allocated(this%possible_powers)) allocate(this%possible_powers(exponent+1))
    this%possible_powers = (/(j,j=0,power*exponent,power)/)
  end subroutine multinomial_initialize

  !!<summary>Returns the number of different ways to partition an n-element
  !!set into disjoint subsets of sizes k1, ..., km.</summary>
  !!<parameter name="sequencei">an un-normed tuple of form (k1, k2,
  !!k3)."</parameter>
  integer(lint) function nchoosekm(this, sequencei)
    class(Multinomial), intent(in) :: this
    integer, intent(in) :: sequencei(:)
    integer :: j, i
    integer :: nsum
    integer :: normseq(size(sequencei,1))
    integer(lint) :: pcoeff

    if (.not. all(mod(sequencei, this%power) == 0)) then
       nchoosekm = 0
       pcoeff = 1
    else
       normseq = sequencei/this%power
       nchoosekm = 1
       do j = 1, size(sequencei,1)
          nsum = sum(normseq(1:j))
          nchoosekm = checked_mul(nchoosekm, nchoosek(nsum, normseq(j)))
          !!<comments>Now add the the effects of the contribution from
          !!the coefficients of the variable "inside" the
          !!multinomial.</comments>
          pcoeff = 1
          do i = 1, size(this%arrowings)
             if (this%arrowings(i)) then
                pcoeff = checked_mul(pcoeff, checked_pow(int(this%coeff, lint), normseq(i)))
             end if
          end do
       end do
    end if
    nchoosekm = checked_mul(nchoosekm, pcoeff)
  end function nchoosekm

  !!<summary>This implementation was taken from "Binomial Coefﬁcient
  !!Computation: Recursion or Iteration?" by Yannis Manolopoulos, ACM
  !!SIGCSE Bulletin InRoads, Vol.34, No.4, December
  !!2002. http://delab.csd.auth.gr/papers/SBI02m.pdf It is supposed to
  !!be robust against large, intermediate values and to have optimal
  !!complexity.</summary>
  function nchoosek(n,k)
    integer(lint) :: nchoosek
    integer, intent(in) :: n, k

    !!<local name="t">Variable to accumulate answer in.</local>
    integer(lint) :: t
    integer :: i

    if (k < 0 .or. k > n) then
       nchoosek = 0
       return
    end if
    if (k==0 .and. n == 0) then
       nchoosek = 1
       return
    end if
    t = 1
    if (k<n-k) then
       do i = n, n-k+1, -1
          t = checked_mul(t, int(i, lint))/(n-i+1)
       end do
    else
       do i = n, k+1, -1
          t = checked_mul(t, int(i, lint))/(n-i+1)
       end do
    end if
    nchoosek = t
  end function nchoosek

  !!<summary>Uses a group and concentrations to find the number of
  !!unique arrangements as described by polya.</summary>
  !!<parameter name="concentrations" regular="true">A list of integers
  !!specifying how many of each coloring should be present in each of
  !!the enumerated lists.</parameter>
  !!<parameter name="group" regular="true">Group operations for
  !!permuting the colorings. Rows are operations, columns are the
  !!integer permutations describing the operation.</parameter>
  !!<parameter name="polynomials">A list of integers where the index
  !!is the power on the variables in the multinomial and the value is
  !!the degeneracy of that multinomial in the group
  !!operation.</parameter>
  !!<parameter name="decompose" regular="true">Specifies whether the
  !!r-cycle structure of the polynomials array should be found
  !!explicitly.</parameter>
  !!<parameter name="arrows" regular="true">The number of types of
  !!elements that have arrows on them.</parameter>
  !!<parameter name="agroup" regular="true">The group operations for
  !!the arrow permutations.</parameter>
  integer(lint) function polya(concentrations, group, agroup, arrows, polynomials, decompose)
    integer, allocatable, intent(in) :: concentrations(:)
    integer, intent(in) :: group(:,:)
    integer, optional, intent(inout) :: polynomials(size(group,1),size(group,2),2)
    logical, optional :: decompose
    integer, optional, intent(in) :: agroup(:,:)
    integer, optional, intent(in) :: arrows

    !!<local name="polyndict">A dictionary of the unique products of
    !!multinomials in the polya calculation.</local>
    !!<local name="mult">A mx2 array of the powers and degeneracies of
    !!each multinomial in a product.</local>
    !!<local name="operation">Temporary variable for holding a single
    !!group operation.</local>
    !!<local name="arrow_operation">Temporary variable for holding a single
    !!arrow permutation.</local>
    !!<local name="visitedp,visitedc">Temporary array for keeping
    !!track of which operation elements have already been visited when
    !!trying to determine the r-cycle structure of the group
    !!operation.</local>
    class(Product), allocatable :: polyndict(:)
    integer, allocatable :: mult(:,:), visitedc(:), arrow_cycle_len(:), arrow_operation(:)
    integer :: operation(size(group,2))
    integer :: visitedp(size(group,2))
    ! integer :: visitedp(size(group,2)), visitedc(size(group,2))
    !!<local name="cursor">Points to the current element in the group
    !!operation that is being visited.</local>
    !!<local name="vindex">Temporary, used to find the location of the
    !!next operation to process when finding the r-cycles.</local>
    !!<local name="powers">Temporary, the value r for the r-cycle.</local>
    !!<local name="m">The number of unique multinomials in the product.</local>
    !!<local name="mindex">The index of the degeneracy for the lowest
    !!valued r-cycle left in the polynomials array. Corresponds to the
    !!value r.</local>
    !!<local name="dupindex">The index of the Product instance in
    !!polyndict that has the same multinomial set as the one for the
    !!current group operation.</local>
    !!<parameter name="pused">The number of unique Product instances
    !!created so far.</parameter>
    !!<local name="arrow_cycle_len">An integer array that stores the
    !!length of the arrows cyles.</local>
    !!<local name="cyc_len">An integer for th current arrow
    !!cycle.</local>
    !!<local name="arrowings">A logical array indicating the arrows
    !!locations in the concentration array.</local>
    !!<local name="coef">The coefficient to the variables do to the
    !!presence of arrows.</local>
    integer :: cursor(1), vindex(1), powers, coef
    integer :: i, j, m, mindex, dupindex, pused = 0, k
    logical :: ldecomp, arrowings(size(concentrations,1))
    integer :: cyc_len
    !!<local name="total">The sum over the group operations of the
    !!number of fixed colorings (Burnside's lemma).</local>
    integer(lint) :: total
    pused = 0

    ! This checks that the specified concentration matches the number
    ! of sites the group is acting on.
    if (sum(concentrations) .ne. size(group,2)) then
       stop "Error, the concentrations don't add up to the number of sites being used!"
    end if

    arrowings = .false.

    if (present(arrows)) then
       do i = (size(arrowings)-arrows+1), size(arrowings)
          arrowings(i) = .true. 
       end do
       allocate(visitedc(size(agroup,2)),arrow_cycle_len(size(agroup,2)),arrow_operation(size(agroup,2)))
    end if
    !These checks allow a pre-compiled r-cycle structure for the group
    !to be passed in as the form of the polynomials array.
    if (.not. present(polynomials)) then
       polynomials = 0
       ldecomp = .true.
    else
       if (present(decompose)) then
          ldecomp = decompose
          polynomials = 0
       else
          ldecomp = .false.
       end if
    end if

    allocate(polyndict(size(group,1)))

    do i=1, size(group,1)
       if (.not. present(polynomials) .or. ldecomp) then
          operation = group(i,:)
          visitedp = 0          
          j = 1

          if (present(arrows)) then
             arrow_operation = agroup(i,:)
             visitedc = 0
             arrow_cycle_len = 0
             do while(any(visitedc == 0))
                cyc_len = 1
                cursor = minloc(visitedc)
                vindex = minloc(visitedc)
                visitedc(cursor(1)) = 1
                cursor = arrow_operation(cursor(1))
                do while(cursor(1) /= vindex(1))
                   visitedc(cursor(1)) = 1
                   cyc_len = cyc_len + 1
                   cursor = arrow_operation(cursor(1))
                end do
                arrow_cycle_len(j) = cyc_len
                j = j + 1
             end do
          end if

          do while(any(visitedp == 0))
             cursor = minloc(visitedp)
             vindex = minloc(visitedp)
             powers = 1
             visitedp(cursor(1)) = 1
             cursor = operation(cursor(1))
             do while(cursor(1) /= vindex(1))
                visitedp(cursor(1)) = 1
                powers = powers + 1
                cursor = operation(cursor(1))
             end do
             coef = 0
             if (present(arrows)) then
                do k = 1, size(arrow_cycle_len)
                   if (arrow_cycle_len(k) /= 0) then
                      if (mod(powers,arrow_cycle_len(k)) == 0) then
                         coef = coef + arrow_cycle_len(k)
                      end if
                   end if
                end do
             end if
             polynomials(i,powers,1) = polynomials(i,powers,1) + 1
             polynomials(i,powers,2) = coef
          end do
       end if

       !We now know the powers and degeneracies of all the r-cycles in
       !the group operation.  Create the 2D multinomial array that
       !defines r,d for each M_j^r.
       m = count(polynomials(i,:,1) .gt. 0)
       allocate(mult(m,3))
       mindex = 1
       do j=1, size(polynomials, 2)
          if (polynomials(i,j,1) .gt. 0) then
             mult(mindex,1) = j
             mult(mindex,2) = polynomials(i,j,1)
             mult(mindex,3) = polynomials(i,j,2)
             mindex = mindex + 1
          end if
       end do
       
       !Find out if any of the existing products has this multinomial
       !set already.
       dupindex = 0
       do j=1, pused
          if (all(shape(polyndict(j)%multinom_rd) .eq. shape(mult)) .and. allocated(polyndict(j)%multinom_rd)) then
             if (all(polyndict(j)%multinom_rd .eq. mult)) then
                polyndict(j)%coefficient = polyndict(j)%coefficient + 1
                dupindex = j
             end if
          end if
       end do

       if (dupindex == 0) then
          !We found no duplicate product in the set already, just
          !initialize the next empty slot
          pused = pused + 1
          call polyndict(pused)%initialize(1, concentrations, mult, arrowings)
       end if
       if (allocated(mult)) then 
          deallocate(mult)
       end if
    end do

    total = 0
    do i = 1, pused
       total = checked_add(polyndict(i)%coeff(), total)
    end do
    !The sum over a group is an exact multiple of the group order. A
    !nonzero remainder means the operations passed in are not a group.
    if (mod(total, int(size(group,1), lint)) /= 0) then
       error stop "Error, the sum over the group operations is not divisible by their number; the operations do not form a group."
    end if
    polya = total/size(group,1)

    if (present(arrows)) then
       deallocate(visitedc,arrow_cycle_len,arrow_operation)
    end if
    deallocate(polyndict)
  end function polya
end MODULE classes
