

program hello
	!-----------------------------------------------------------------------
	!" written by Armin Makani"
	! This program simulates a diffusive sandpile model on a two-dimensional
	! lattice of size Lx × Ly with open boundary conditions.
	!
	! At each discrete time step, add_num grains are added randomly to the
	! system. A lattice site becomes unstable and topples when its height
	! exceeds the critical threshold h_c.
	!
	! During an avalanche process, if the total number of topplings exceeds
	! the prescribed toppling_limit, a diffusive (smoothing) mechanism is
	! activated. In this regime, excess grains are redistributed to
	! neighboring sites according to the smoothing_limit parameter, which
	! controls the diffusion strength.
	!
	! This approach prevents runaway avalanches and allows the study of
	! diffusion-assisted relaxation in self-organized critical systems.
    !
    ! Av_Occ_Samp records which samples contain an avalanche.
    ! mts stores avalanche masses.
	!-----------------------------------------------------------------------
    implicit none

    integer, parameter :: Lx = 64, Ly = 64, area = Lx*Ly, n_sample = 3000000, h_c = 40.0, add_num = 10
    integer, parameter :: toppling_limit = 10, smoothing_limit = 160
    real, parameter :: ksi = smoothing_limit/real(toppling_limit)
    integer :: h(0:Lx+1,0:Ly+1), old_state(0:Lx+1,0:Ly+1), stackx(area), stacky(area), Av_Occ_Samp(n_sample)
    integer :: N_N_x(4), N_N_y(4), Neigh_Energies(4), min_indices(4), max_indices(4)
    logical :: toppled(Lx,Ly), listed(Lx,Ly), run_avalanche, Sand_Transfer_1, Sand_Transfer_2
    logical :: longitudinal_perc, percolation, transversal_perc
    integer :: i, j, i0, j0, k, sample, n_toppling, i_r, j_r, neigh_counter, ne, min_counter, max_counter
    integer :: dE_1, dE_2, min_index, max_index, smoothing_counter, p, q, av_counter, config_counter
    integer :: rand_smoothed_label_1, rand_smoothed_label_2, max_ssi, min_ssi, max_val, min_val, pp, qq
    integer :: percolation_counter, m , n, m_avalanche
    real    :: r, h_bar, summation, t_list(n_sample), h_bar_list(n_sample), mts(n_sample)
    character(len=1024) :: filename, filenamee, adjustedFname, adjustedFnamee
    character(len=15)  :: counter_str
    !! ***************************************************************************************
    h = 0
    n_toppling = 0
    av_counter = 0
    Av_Occ_Samp = 0
    config_counter = 0
    percolation_counter = 0

    call random_seed()
    call init_random_seed()

    do i=1,Lx
    do j=1,Ly
        call random_number(r)
        h(i,j) = int(h_c*r)+1
    end do
    end do

    print *, 'ksi', ksi

    do sample = 1 , n_sample
        k = 0
        run_avalanche = .false.
        listed(:,:) = .false.
        toppled(:,:) = .false.
        old_state = h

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
                !####################################################################
                if (n_toppling > toppling_limit) then

                    n_toppling = 0
                    smoothing_counter = 0

                    do while(smoothing_counter <= smoothing_limit)
                        neigh_counter = 0
                        Sand_Transfer_1 = .false.
                        Sand_Transfer_2 = .false.
                        min_indices = -10
                        N_N_x = -10
                        N_N_y = -10
                        max_ssi = 0
                        min_ssi = 0
                        Neigh_Energies = -10
                        call random_number(r)
                        i_r = int(r*Lx)+1
                        call random_number(r)
                        j_r = int(r*Ly)+1


                        !&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
                        if (h(i_r, j_r)<=40)then
                            !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                            if (i_r < Lx .and. h(i_r + 1, j_r) <= 40) then
                                neigh_counter = neigh_counter + 1
                                N_N_x(neigh_counter) = i_r + 1
                                N_N_y(neigh_counter) = j_r
                            end if
                            if (i_r > 1 .and. h(i_r - 1, j_r) <= 40) then
                                neigh_counter = neigh_counter + 1
                                N_N_x(neigh_counter) = i_r - 1
                                N_N_y(neigh_counter) = j_r
                            end if
                            if (j_r < Ly .and. h(i_r, j_r + 1) <= 40) then
                                neigh_counter = neigh_counter + 1
                                N_N_x(neigh_counter) = i_r
                                N_N_y(neigh_counter) = j_r + 1
                            end if
                            if (j_r > 1 .and. h(i_r, j_r - 1) <= 40) then
                                neigh_counter = neigh_counter + 1
                                N_N_x(neigh_counter) = i_r
                                N_N_y(neigh_counter) = j_r - 1
                            end if
                            !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                            !####################################################
                            if (neigh_counter == 0) then
                                ! Do nothing
                            else
                                do ne = 1, neigh_counter
                                    Neigh_Energies(ne) = h(N_N_x(ne),N_N_y(ne))
                                end do

                                !!! (max_1)
                                max_val = Neigh_Energies(1)
                                Do ne = 2, neigh_counter
                                    if (Neigh_Energies(ne) > max_val) then
                                        max_val = Neigh_Energies(ne)
                                    end if
                                end Do
                                !!! (max_2)
                                max_counter = 0
                                Do ne = 1, neigh_counter
                                    if (Neigh_Energies(ne) == max_val) then
                                        max_counter = max_counter + 1
                                        max_indices(max_counter) = ne
                                    end if
                                end Do
                                max_index = max_indices(1)
                                !!! (max_3)
                                dE_1 = int((h(N_N_x(max_index), N_N_y(max_index)) - h(i_r,j_r))/2.0)
                                !!! (max_4)
                                if (max_counter > 1)then
                                    call random_number(r)
                                    rand_smoothed_label_2 = int(r * max_counter) + 1
                                    max_ssi = max_indices(rand_smoothed_label_2)
                                else if (max_counter == 1)then
                                    max_ssi = max_index
                                end if
                                !!! (max 5)
                                 if (dE_1 > 0)then
                                    h(N_N_x(max_ssi), N_N_y(max_ssi)) = h(N_N_x(max_ssi), N_N_y(max_ssi)) - dE_1
                                    h(i_r,j_r) = h(i_r,j_r) + dE_1
                                    Sand_Transfer_1 = .true.
                                end if
                                !!!(min_1)
                                min_val = Neigh_Energies(1)
                                Do ne = 2, neigh_counter
                                    if (Neigh_Energies(ne) < min_val) then
                                        min_val = Neigh_Energies(ne)
                                    end if
                                end Do
                                !!!(min_2)
                                min_counter = 0
                                Do ne = 1, neigh_counter
                                    if (Neigh_Energies(ne) == min_val) then
                                        min_counter = min_counter + 1
                                        min_indices(min_counter) = ne
                                    end if
                                end Do
                                min_index = min_indices(1)
                                !!!(min_3)
                                dE_2 = int((h(i_r,j_r) - h(N_N_x(min_index), N_N_y(min_index)))/2.0)
                                !!!(min 4)
                                if (min_counter > 1)then
                                    call random_number(r)
                                    rand_smoothed_label_1 = int(r * min_counter) + 1
                                    min_ssi = min_indices(rand_smoothed_label_1)
                                else if(min_counter == 1) then
                                    min_ssi = min_index
                                end if
                                !!!(min_5)
                                if (dE_2 > 0)then
                                    h(i_r,j_r) = h(i_r,j_r) - dE_2
                                    h(N_N_x(min_ssi), N_N_y(min_ssi)) = h(N_N_x(min_ssi), N_N_y(min_ssi)) + dE_2
                                    Sand_Transfer_2 = .true.
                                end if

                                if ((Sand_Transfer_1 .eqv. .true.) .or. (Sand_Transfer_2 .eqv. .true.)) then
                                    smoothing_counter = smoothing_counter + 1
                                else
                                    if (ratio_func(h, Lx, Ly, h_c) <= 0.2) then
                                        exit
                                    end if
                                end if
                            end if
                            !###################################################################################
                        end if
                    !&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
                    end do
                end if
            end do
        end do


        !!*********************************************************
        summation = sum(h)
        h_bar = summation/real(area)
        t_list(sample) = sample
        h_bar_list(sample) = h_bar
        !**********************************************************
        !! Avalanche Mass Calculation *****************************
        m_avalanche = 0
        do m=1,Lx
        do n=1,Ly
            if(toppled(m,n)) m_avalanche = m_avalanche + 1
        end do
        end do
        mts(sample) = m_avalanche
        !!#########################################################
        if (run_avalanche .eqv. .true.) then
            av_counter = av_counter + 1
            Av_Occ_Samp(av_counter) = sample
        end if
        !!#########################################################
        if (sample > 1.2*Lx*Ly) then

            !*****************************************
            write (filename, "(I7,A4)") sample, ".csv"
            adjustedFname = trim(adjustl(filename))
            Open(sample, file = adjustedFname)
            Do q = 0 , Lx + 1
                write(sample,'(66(i2.1,2x))') h(q,:)
            End Do
            Close(sample)
            !******************************************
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
                    percolation_counter = percolation_counter + 1

                    write(counter_str, '(I0)') percolation_counter

					! This is the directory that you must determin for saving previous states
                    filenamee = '/home/morteza2/Armin/pc/1/' // trim(counter_str) // '.csv'
                    adjustedFnamee = trim(adjustl(filenamee))
                    Open(percolation_counter, file = adjustedFnamee)
                    Do q = 0 , Lx + 1
                        write(percolation_counter,'(66(i2.1,2x))') old_state(q,:)
                    End Do
                    Close(percolation_counter)


                end if

            end if

        end if
        !!*********************************************************
        if (mod(sample, 1000) == 0) then

			!This is the directory that you use to save energy of lattice vs. time.
            open(unit = 0, file = '/home/najafi/Armin/BTW/others/h_bar_vs_t_2.txt')
            Do p = 1, sample
                write(0,*) t_list(p),' ',h_bar_list(p)
            End Do
            close(unit = 0)

            open(unit = 00,file = '/home/najafi/Armin/BTW/others/Av_Occ_Samp_2.txt')
            Do p = 1, sample
                write(00,*) Av_Occ_Samp(p)
            End Do
            close(unit = 00)

            open(unit = 000, file = '/home/najafi/Armin/BTW/others/mts_2.txt')
            Do p = 1, sample
                write(000,*) mts(p)
            End Do
            close(unit = 000)

        end if

    end do

    contains

    !######################################################################

    function ratio_func(h, Lx, Ly, h_c) result(ratio_value)
        integer, intent(in) :: Lx, Ly, h_c
        integer, intent(inout):: h(0:Lx+1,0:Ly+1)
        real :: ratio_value, r
        integer :: N_N_x(4), N_N_y(4), Neigh_Energies(4), min_indices(4), max_indices(4)
        integer :: dE_1, dE_2, i_r, j_r, rand_smoothed_label_1, rand_smoothed_label_2, max_ssi, min_ssi, max_val, min_val
        integer :: neigh_counter, ne, min_counter, max_counter, min_index, max_index, suitable_sites
        logical :: Sand_Transfer_1, Sand_Transfer_2
        neigh_counter = 0
        Sand_Transfer_1 = .false.
        Sand_Transfer_2 = .false.
        min_indices = -10
        max_indices = -10
        N_N_x = -10
        N_N_y = -10
        max_ssi = 0
        min_ssi = 0
        Neigh_Energies = -10
        suitable_sites = 0

        Do i_r = 1 , Lx
            Do j_r = 1 , Ly

                !&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
                if (h(i_r, j_r)<=h_c)then
                    !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    if (i_r < Lx .and. h(i_r + 1, j_r) <= h_c) then
                        neigh_counter = neigh_counter + 1
                        N_N_x(neigh_counter) = i_r + 1
                        N_N_y(neigh_counter) = j_r
                    end if
                    if (i_r > 1 .and. h(i_r - 1, j_r) <= h_c) then
                        neigh_counter = neigh_counter + 1
                        N_N_x(neigh_counter) = i_r - 1
                        N_N_y(neigh_counter) = j_r
                    end if
                    if (j_r < Ly .and. h(i_r, j_r + 1) <= h_c) then
                        neigh_counter = neigh_counter + 1
                        N_N_x(neigh_counter) = i_r
                        N_N_y(neigh_counter) = j_r + 1
                    end if
                    if (j_r > 1 .and. h(i_r, j_r - 1) <= h_c) then
                        neigh_counter = neigh_counter + 1
                        N_N_x(neigh_counter) = i_r
                        N_N_y(neigh_counter) = j_r - 1
                    end if
                    !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    !####################################################
                    if (neigh_counter == 0) then
                        ! Do nothing
                    else
                        do ne = 1, neigh_counter
                            Neigh_Energies(ne) = h(N_N_x(ne),N_N_y(ne))
                        end do

                        !!! (max_1)
                        max_val = Neigh_Energies(1)
                        Do ne = 2, neigh_counter
                            if (Neigh_Energies(ne) > max_val) then
                                max_val = Neigh_Energies(ne)
                            end if
                        end Do
                        !!! (max_2)
                        max_counter = 0
                        Do ne = 1, neigh_counter
                            if (Neigh_Energies(ne) == max_val) then
                                max_counter = max_counter + 1
                                max_indices(max_counter) = ne
                            end if
                        end Do
                        max_index = max_indices(1)
                        !!! (max_3)
                        dE_1 = int((h(N_N_x(max_index), N_N_y(max_index)) - h(i_r,j_r))/2.0)
                        !!! (max_4)
                        if (max_counter > 1)then
                            call random_number(r)
                            rand_smoothed_label_2 = int(r * max_counter) + 1
                            max_ssi = max_indices(rand_smoothed_label_2)
                        else if (max_counter == 1)then
                            max_ssi = max_index
                        end if
                        !!! (max 5)
                         if (dE_1 > 0)then
                            h(N_N_x(max_ssi), N_N_y(max_ssi)) = h(N_N_x(max_ssi), N_N_y(max_ssi)) - dE_1
                            h(i_r,j_r) = h(i_r,j_r) + dE_1
                            Sand_Transfer_1 = .true.
                        end if
                        !!!(min_1)
                        min_val = Neigh_Energies(1)
                        Do ne = 2, neigh_counter
                            if (Neigh_Energies(ne) < min_val) then
                                min_val = Neigh_Energies(ne)
                            end if
                        end Do
                        !!!(min_2)
                        min_counter = 0
                        Do ne = 1, neigh_counter
                            if (Neigh_Energies(ne) == min_val) then
                                min_counter = min_counter + 1
                                min_indices(min_counter) = ne
                            end if
                        end Do
                        min_index = min_indices(1)
                        !!!(min_3)
                        dE_2 = int((h(i_r,j_r) - h(N_N_x(min_index), N_N_y(min_index)))/2.0)
                        !!!(min 4)
                        if (min_counter > 1)then
                            call random_number(r)
                            rand_smoothed_label_1 = int(r * min_counter) + 1
                            min_ssi = min_indices(rand_smoothed_label_1)
                        else if(min_counter == 1) then
                            min_ssi = min_index
                        end if
                        !!!(min_5)
                        if (dE_2 > 0)then
                            h(i_r,j_r) = h(i_r,j_r) - dE_2
                            h(N_N_x(min_ssi), N_N_y(min_ssi)) = h(N_N_x(min_ssi), N_N_y(min_ssi)) + dE_2
                            Sand_Transfer_2 = .true.
                        end if

                        if ((Sand_Transfer_1 .eqv. .true.) .or. (Sand_Transfer_2 .eqv. .true.)) then
                            suitable_sites = suitable_sites + 1
                        end if

                        neigh_counter = 0
                        Sand_Transfer_1 = .false.
                        Sand_Transfer_2 = .false.
                        min_indices = -10
                        N_N_x = -10
                        N_N_y = -10
                        max_ssi = 0
                        min_ssi = 0
                        Neigh_Energies = -10

                    end if
                end if
            end Do
        end Do
        ratio_value = (suitable_sites/(real(Lx*Ly))) * 100
    end function ratio_func
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!1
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
