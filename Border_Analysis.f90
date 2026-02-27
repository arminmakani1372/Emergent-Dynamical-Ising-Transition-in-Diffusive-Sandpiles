module MOD_BTW


	! This module performs border analysis on precomputed square sandpile configurations.
	! It labels clusters using the Hoshen–Kopelman algorithm, then computes each cluster’s
	! loop length, mass, and radius of gyration. The input is a list of CSV files containing
	! configurations; each square grid must be reshaped into a 1D array in row-wise order.
	! Output files store the loop length, radius of gyration, and mass for clusters in each configuration.


    integer, parameter :: Lx=256, Ly=256 ,  s=Lx*Ly
    logical           :: g(0:Lx+1,0:Ly+1)
    logical           :: valid_sample, percolation
    integer           :: mass,l,n_P,n_sample
    integer           :: toppled(Lx,Ly),X(s),Y(s),np(s),n_r(0:Lx),n_l(0:s),n_m(0:s)
    real              :: PP,SCP,rg, av_log_l(0:500),av_log_r(0:500),av_log_m(0:500)

    contains

subroutine find_cluster

    implicit none

    integer, allocatable :: tempo(:,:)
    integer :: i,j,n_c,c1,c2,maxim,minim,n,m,color,maxtemp,i_init,j_init

    allocate(tempo(0:Lx+1,0:Ly+1))


    do i=1,Lx
    do j=1,Ly
        read(100,*) toppled(i,j)
    end do
    end do

    tempo(:,:) = 0
    n_c = 0
    do i=1,s
        np(i) = i
    end do
    do i=1,Lx
    do j=1,Ly
        if(toppled(i,j)==1) tempo(i,j) = -1
    end do
    end do

    do i=1,Lx
    do j=1,Ly
        if(tempo(i,j)==-1) then

            if(tempo(i-1,j)==0 .and. tempo(i,j-1)==0) then

                n_c         = n_c +1
                tempo(i,j)  = n_c
                np(n_c)     = n_c

            else if(tempo(i-1,j)>0 .and. tempo(i,j-1)>0) then

                c1 = proper(tempo(i-1,j))
                c2 = proper(tempo(i,j-1))
                maxim = Max0(c1,c2)
                minim = Min0(c1,c2)
                tempo(i,j) = minim
                if(maxim .ne. minim) np(maxim) = minim

            else if(tempo(i-1,j)>0) then

                tempo(i,j) = tempo(i-1,j)

            else if(tempo(i,j-1)>0) then

                tempo(i,j) = tempo(i,j-1)

            end if
        end if
    end do
    end do

    maxtemp = -1
    do i=1,Lx
    do j=1,Ly
        if(tempo(i,j) > 0) tempo(i,j) = proper(tempo(i,j))
        if(tempo(i,j)>maxtemp) maxtemp=tempo(i,j)
    end do
    end do

    do color=1,maxtemp
        g = .false.
        mass = 0
        do m=1,Lx
        do n=1,Ly
            if(tempo(m,n)==color)  then
                g(m,n) = .true.
                if(mass ==0) then
                    i_init = m
                    j_init = n
                end if
                mass = mass + 1
            end if
        end do
        end do

        if(mass>6) call domainwall(i_init,j_init)
        g = .false.
    end do

end subroutine Find_cluster

!********************************************************************************************
!********************************************************************************************

recursive function Proper(xx) result (val)
    implicit none

    integer, intent(in) :: xx
    integer :: val

    if(np(xx) == xx)then
        val = xx
    else
        val = Proper(np(xx))
    end if

end function

!******************************************************************************************
!******************************************************************************************

subroutine domainwall(A,B)

implicit none

! variable

integer, intent(in) :: A,B
integer :: i,j,deltax,deltay,t,max_i,max_j,min_i,min_j
real    :: xCOM, yCOM, rg_sq

! body

  n_sample     = n_sample + 1
  valid_sample = .true.
  percolation  = .false.
  rg_sq = 0.0
  xCOM  = 0
  yCOM  = 0

  i      = A
  j      = B
  X(1)   = i - 1
  y(1)   = j - 1
  max_i  = i
  min_i  = i
  max_j  = j
  min_j  = j
  deltax = 1
  deltay = 0
  t = 1
  l = 0

11 if(deltax == 1 .and. deltay == 0) then
     if(g(i,j-1)) then
       deltax = 0
       deltay = -1
       go to 12
     else if(g(i,j)) then
       deltax = 1
       deltay = 0
       go to 12
     else
       deltax = 0
       deltay = 1
       go to 12
     end if
   end if

   if(deltax == 0 .and. deltay == -1) then
     if(g(i-1,j-1)) then
       deltax = -1
       deltay = 0
       go to 12
     else if(g(i,j-1)) then
       deltax = 0
       deltay = -1
       go to 12
     else
       deltax = 1
       deltay = 0
       go to 12
     end if
   end if

   if(deltax == 0 .and. deltay == 1) then
     if(g(i,j)) then
       deltax = 1
       deltay = 0
       go to 12
     else if(g(i-1,j)) then
       deltax = 0
       deltay = 1
       go to 12
     else
       deltax = -1
       deltay = 0
       go to 12
     end if
   end if

   if(deltax == -1 .and. deltay == 0) then
     if(g(i-1,j)) then
       deltax = 0
       deltay = 1
       go to 12
     else if(g(i-1,j-1)) then
       deltax = -1
       deltay = 0
       go to 12
     else
       deltax = 0
       deltay = -1
       go to 12
     end if
   end if
12 X(t+1) = X(t) + deltax
   Y(t+1) = Y(t) + deltay
   i = i + deltax
   j = j + deltay
   if(max_i<i) max_i = i
   if(min_i>i) min_i = i
   if(max_j<j) max_j = j
   if(min_j>j) min_j = j
   if(i==1 .or. i==Lx .or. j==1 .or. j==Ly) valid_sample = .false.
   t = t + 1
   xCOM = xCOM + X(t)
   yCOM = yCOM + Y(t)
   if (X(t) .ne. X(1) .or. Y(t) .ne. Y(1))  go to 11

   if(valid_sample) then
       l = t - 1
       xCOM = xCOM/(real(l))
       yCOM = yCOM/(real(l))
       do i=1,t-1
         rg_sq = rg_sq + (1.0/(real(l)))*((X(i)-xCOM)**2 + (Y(i)-yCOM)**2)
       end do
       rg = sqrt(rg_sq)
   else
       if(Abs(max_i-min_i)>Lx-0.5 .or. Abs(max_j-min_j)>Ly-0.5) then
            percolation = .true.
            n_P = n_P + 1
       end if
   end if

   write (108,*) mass,l,rg



   end subroutine domainwall

   !****************************************************

   end module

   !***************************************************
program contour_loops

! in this code, you must reshape 2D array into 1D array row-wise.

use MOD_BTW
implicit none

    character(len=1024) :: filename, fname, adjustedFname
    integer :: ios, sample, unit_num

    sample = 0
    open(unit=10, file='/home/najafi/Desktop/Armin_NN/256/time_lists/perc_list_1.txt', status='old', action='read')
    !open(unit=10, file='/home/armin/Desktop/ff/csv_file_list.txt', status='old', action='read')


    do

        read(10, '(A)', iostat=ios) filename
        if (ios /= 0) exit

        sample = sample + 1

        !write(fname, "(A27,I7,A4)") "/home/armin/Desktop/ff/mlr_", sample,".csv"
        write(fname, "(A57,I7,A4)") "/home/najafi/Desktop/Armin_NN/256/time_lists/loops/1/mlr_", sample,".csv"

        adjustedFname = trim(adjustl(fname))

        print *, 'Processing file: ', trim(filename)

        unit_num = 108

        open(unit = 100, file = filename)
        open(unit = unit_num, file = adjustedFname)

        call find_cluster

        close(unit_num)
        close(100)

    end do

end program contour_loops

