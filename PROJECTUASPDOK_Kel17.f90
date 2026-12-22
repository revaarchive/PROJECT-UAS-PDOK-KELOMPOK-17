program analisis_sst_chla_rk4
    implicit none
    integer, parameter :: maxdata = 100
    integer, parameter :: daftar(5) = [1, 2, 5, 10, 20]
    integer :: nsub = 10, k
    real(8), parameter :: kapasitas = 2.8d0, mumax = 1.0d0, topt = 28.5d0
    real(8), parameter :: sigmat = 2.0d0, mortalitas = 0.35d0
    integer :: n, i, ios
    integer :: tahun(maxdata), bulan(maxdata)
    real(8) :: sst(maxdata), chla(maxdata), sim(maxdata), res(maxdata)
    real(8) :: rata_sst, rata_chla, sxy, sxx, syy, r, rmse, mae, bias, c
    real(8) :: a, b, c0, waktu, eksak, numerik

    open(unit=10, file='data_sst_chla.dat', status='old', action='read', iostat=ios)
    if (ios /= 0) stop "ERROR: data_sst_chla.dat tidak ditemukan"
    read(10, *, iostat=ios) n
    if (ios /= 0) stop "ERROR: jumlah data tidak terbaca"
    if (n < 2 .or. n > maxdata) stop "ERROR: jumlah data tidak valid"
    do i = 1, n
        read(10, *, iostat=ios) tahun(i), bulan(i), sst(i), chla(i)
        if (ios /= 0) stop "ERROR: baris data tidak valid"
        if (bulan(i) < 1 .or. bulan(i) > 12) stop "ERROR: bulan tidak valid"
        if (chla(i) <= 0.0d0) stop "ERROR: Chl-a harus positif"
    end do
    close(10)

    rata_sst = sum(sst(1:n)) / n
    rata_chla = sum(chla(1:n)) / n
    sxy = sum((sst(1:n) - rata_sst) * (chla(1:n) - rata_chla))
    sxx = sum((sst(1:n) - rata_sst)**2)
    syy = sum((chla(1:n) - rata_chla)**2)
    r = 0.0d0
    if (sxx > 0.0d0 .and. syy > 0.0d0) r = sxy / sqrt(sxx*syy)

    c = chla(1)
    sim(1) = c
    do i = 1, n-1
        call rk4(c, sst(i), sst(i+1), dble(hari_bulan(tahun(i), bulan(i))))
        sim(i+1) = c
    end do

    res(1:n) = sim(1:n) - chla(1:n)
    rmse = sqrt(sum(res(1:n)**2) / n)
    mae = sum(abs(res(1:n))) / n
    bias = sum(res(1:n)) / n

    print '(A,I6)',    "Jumlah data   : ", n
    print '(A,F12.5)', "Rata-rata SST : ", rata_sst
    print '(A,F12.5)', "Rata-rata Chl : ", rata_chla
    print '(A,F12.5)', "Pearson r     : ", r
    print '(A,F12.5)', "RMSE          : ", rmse
    print '(A,F12.5)', "MAE           : ", mae
    print '(A,F12.5)', "Bias          : ", bias

    open(unit=20, file='hasil_simulasi_sst_chla.dat', status='replace', action='write')
    write(20, '(A)') "TAHUN BULAN SST CHLA_OBS CHLA_SIM RESIDUAL"
    do i = 1, n
        write(20, '(I4,1X,I2,4(1X,F12.5))') tahun(i), bulan(i), sst(i), chla(i), sim(i), res(i)
    end do
    close(20)
    print *, "Hasil disimpan di hasil_simulasi_sst_chla.dat"

    ! UJI AKURASI RK4: SST konstan = topt, dibandingkan solusi eksak
    c0 = 1.0d0
    waktu = 10.0d0
    a = mumax - mortalitas
    b = mumax / kapasitas
    eksak = a*c0 / (b*c0 + (a - b*c0)*exp(-a*waktu))

        print *, " "
    print *, "TABEL KONVERGENSI RK4 (SST konstan)"
    print '(A,F14.8)', "Solusi eksak  : ", eksak
    print '(A6,A10,A16,A14)', "nsub", "dt(hari)", "RK4", "Galat"

    do k = 1, size(daftar)
        nsub = daftar(k)
        numerik = c0          ! harus diulang dari nilai awal
        call rk4(numerik, topt, topt, waktu)
        print '(I6,F10.3,F16.8,ES14.3)', nsub, waktu/nsub, numerik, abs(numerik - eksak)
    end do
contains

    ! dC/dt = mu(T) C (1 - C/K) - m C
    real(8) function persamaan(suhu, k)
        real(8), intent(in) :: suhu, k
        real(8) :: mu
        mu = mumax * exp(-((suhu - topt)**2) / (2.0d0*sigmat**2))
        persamaan = mu*k*(1.0d0 - k/kapasitas) - mortalitas*k
    end function persamaan

    ! RK4 satu bulan, SST diinterpolasi linear
    subroutine rk4(y, t1, t2, hari)
        real(8), intent(inout) :: y
        real(8), intent(in) :: t1, t2, hari
        real(8) :: dt, f1, f2, f3, f4, a, m, b
        integer :: j
        dt = hari / nsub
        do j = 1, nsub
            a = t1 + (t2 - t1) * (j - 1.0d0) / nsub
            m = t1 + (t2 - t1) * (j - 0.5d0) / nsub
            b = t1 + (t2 - t1) * dble(j) / nsub
            f1 = persamaan(a, y)
            f2 = persamaan(m, y + 0.5d0*dt*f1)
            f3 = persamaan(m, y + 0.5d0*dt*f2)
            f4 = persamaan(b, y + dt*f3)
            y = y + dt/6.0d0 * (f1 + 2.0d0*f2 + 2.0d0*f3 + f4)
            if (y < 0.0d0) y = 0.0d0
        end do
    end subroutine rk4

    integer function hari_bulan(thn, bln)
        integer, intent(in) :: thn, bln
        integer, parameter :: h(12) = [31,28,31,30,31,30,31,31,30,31,30,31]
        hari_bulan = h(bln)
        if (bln == 2 .and. (mod(thn,400) == 0 .or. &
            (mod(thn,4) == 0 .and. mod(thn,100) /= 0))) hari_bulan = 29
    end function hari_bulan

end program analisis_sst_chla_rk4
