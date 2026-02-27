

program hello

    ! This program runs the original BTW sandpile model on an Lx*Ly square lattice.
    ! It executes n_sample trials, storing the mean lattice height in h_bar_list
    ! and the corresponding time steps in t_list. av_counter tracks the number of
    ! avalanche occurrences.

    logical :: longitudinal_perc ,transversal_perc ,percolation
    integer :: i, j, i0, j0, k, sample, n_toppling
    integer :: av_counter, config_counter
    integer :: pp, qq, q, p
    real    :: r, h_bar, summation, t_list(n_sample), h_bar_list(n_sample)
    character(len=1024) :: filename, adjustedFname
    !! ***************************************************************************************
    h = 0
    n_toppling = 0
    av_counter = 0
    Av_Occ_Samp = 0
    config_counter = 0

    call random_seed()
    call init_random_seed()

    do i=1,Lx
    do j=1,Ly
        call random_number(r)
        h(i,j) = int(h_c*r)+1
    end do
    end do


    do sample = 1 , n_sample
        print*, sample
        k = 0
        run_avalanche = .false.
        listed(:,:) = .false.
        toppled(:,:) = .false.
        call random_number(r)
        i0 = int(r*Lx)+1
        call random_number(r)
        j0 = int(r*Ly)+1
        h(i0,j0) = h(i0,j0) + 10
        if(h(i0,j0) > h_c) then
            listed(i0,j0) = .true.
            k = k + 1
            stackx(k) = i0
            stacky(k) = j0
            run_avalanche = .true.
        end if
        do while(k>0)
            i = stackx(k)
            j = stacky(k)
            k = k - 1
            listed(i,j) = .false.
            do while(h(i,j) > h_c)
                h(i,j) = h(i,j) - h_c
                n_toppling  = n_toppling + 1
                toppled(i,j) = .true.
                if(i < Lx) then
                    h(i+1,j) = h(i+1,j) + add_num
                    if(h(i+1,j) > h_c .and. (.not. listed(i+1,j))) then
                        listed(i+1,j) = .true.
                        k = k + 1
                        stackx(k) = i + 1
                        stacky(k) = j
                    end if
                end if
                if(i > 1) then
                    h(i-1,j) = h(i-1,j) + add_num
                    if(h(i-1,j) > h_c .and. (.not. listed(i-1,j))) then
                        listed(i-1,j) = .true.
                        k = k + 1
                        stackx(k) = i - 1
                        stacky(k) = j
                    end if
                end if
                if(j < Ly) then
                    h(i,j+1) = h(i,j+1) + add_num
                    if(h(i,j+1) > h_c .and. (.not. listed(i,j+1))) then
                        listed(i,j+1) = .true.
                        k = k + 1
                        stackx(k) = i
                        stacky(k) = j + 1
                    end if
                end if
                if(j > 1) then
                    h(i,j-1) = h(i,j-1) + add_num
                    if(h(i,j-1)>h_c .and. (.not. listed(i,j-1))) then
                        listed(i,j-1) = .true.
                        k = k + 1
                        stackx(k) = i
                        stacky(k) = j - 1
                    end if
                end if

            end do
        end do

        !! check percolation existence ******************************************************
        percolation = .false.
        longitudinal_perc = .false.
        transversal_perc = .false.
        if (run_avalanche .eqv. .true.) then
            Do pp = 1 , Ly
                do qq = 1 , Ly

                    if ((toppled(1,pp) .eqv. .true.) .and. (toppled(Lx,qq) .eqv. .true.)) then
                        longitudinal_perc = .true.
                    end if

                    if ((toppled(pp,1) .eqv. .true.) .and. (toppled(qq,Ly) .eqv. .true.)) then
                        transversal_perc = .true.
                    end if

                end do
            End Do

            if ((longitudinal_perc .eqv. .true.) .or. (transversal_perc .eqv. .true.)) then
                percolation = .true.
            end if

        end if
            !!*********************************************************
        summation = sum(h)
        h_bar = summation/real(area)
        t_list(sample) = sample
        h_bar_list(sample) = h_bar
        !!#########################################################
        if (run_avalanche .eqv. .true.) then
            av_counter = av_counter + 1
            Av_Occ_Samp(av_counter) = sample
        end if
        !!#########################################################
        if (sample > 0.8 *Lx*Ly) then
            write (filename, "(I7,A4)") sample, ".csv"
            adjustedFname = trim(adjustl(filename))
            Open(sample, file = adjustedFname)
            Do q = 0 , Lx + 1
                write(sample,'(18(i2.1,2x))') h(q,:)
            End Do
            Close(sample)
        end if

    end do

    open(unit = 0, file = '/home/najafi/Desktop/Armin/Original_BTW/h_bar_vs_t_16.txt')
    Do p = 1, n_sample
        write(0,*) t_list(p),' ',h_bar_list(p)
    End Do
    close(unit = 0)

    open(unit = 00,file = '/home/najafi/Desktop/Armin/Original_BTW/Av_Occ_Samp_16.txt')
    Do p = 1, n_sample
        write(00,*) Av_Occ_Samp(p)
    End Do
    close(unit = 00)

    print *, 'project finished'

    contains

    !######################################################################

    SUBROUTINE init_random_seed()

        implicit none

        INTEGER :: i, n, clock
        INTEGER, DIMENSION(:), ALLOCATABLE :: seed

        CALL RANDOM_SEED(size = n)
        ALLOCATE(seed(n))
        CALL SYSTEM_CLOCK(COUNT=clock)
        seed = clock + 37 * (/ (i - 1, i = 1, n) /)
        CALL RANDOM_SEED(PUT = seed)
        DEALLOCATE(seed)

    END SUBROUTINE

end program


