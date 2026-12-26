program hadeeul_nrm_tools
    implicit none

    integer, parameter :: dp = kind(1.0d0)
    
    integer, parameter :: id_len = 40

    integer :: total_animals, idx, sire_idx, dam_idx, io_status, slash_pos, hash_size

    
    integer :: unit_input, unit_triplet, unit_sorted, unit_final, unit_nrm
    integer :: curr_row, curr_col, prev_row, prev_col

    integer, allocatable :: sire_index(:), dam_index(:), hash_index(:)
    real(dp), allocatable :: mendelian_inv(:), nrm_matrix(:,:), ainv_matrix(:,:)
    character(len=id_len), allocatable :: animal_ids(:), hash_keys(:)

    real(dp) :: alpha, curr_val, merged_sum
    
    character(len=256) :: input_path, output_folder, triplet_file, sorted_file, final_ainv_file, dense_nrm_file
    character(len=256) :: csv_line, sort_command
    character(len=id_len) :: animal_str, sire_str, dam_str

    print *, "--- Hadeeul NRM Tools ---"
    print *, "Enter pedigree CSV path:"
    read(*, '(A)') input_path
    input_path = adjustl(input_path)

    !----------------------------
    ! Remove surrounding quotes
    !----------------------------
    if (len_trim(input_path) >= 2 .and. input_path(1:1) == '"') then
        input_path = input_path(2:len_trim(input_path)-1)
    end if

    !-------------------------------
    ! Extract output directory path
    !-------------------------------
    slash_pos = scan(input_path, '\/', back=.true.)
    if (slash_pos > 0) then
        output_folder = input_path(1:slash_pos)
    else
        output_folder = ""
    end if

    triplet_file= trim(output_folder) // "ainv_initial.csv"
    
    sorted_file   =trim(output_folder) // "ainv_sorted.csv"
    
    final_ainv_file =trim(output_folder) // "Ainv_final.csv"
    dense_nrm_file=trim(output_folder) // "NRM_dense.csv"

    !----------------------------------------------------
    ! Open input file and count total animals
    !------------------------------------------------------------
    open(newunit=unit_input, file=trim(input_path), status='old', iostat=io_status)
    if (io_status /= 0) stop "Error: Cannot open input file."

    read(unit_input, '(A)') csv_line
    total_animals = 0
    do
        read(unit_input, '(A)', iostat=io_status) csv_line
        if (io_status /= 0) exit
        if (len_trim(csv_line) > 0) total_animals = total_animals + 1
    end do
    if (total_animals == 0) stop "Error: No animals found in file."

    !----------------------
    ! Allocate memory
    !---------------------------------
    hash_size = total_animals * 2 + 1
    allocate(sire_index(total_animals), dam_index(total_animals))
    allocate(mendelian_inv(total_animals), animal_ids(total_animals))
    allocate(hash_keys(hash_size), hash_index(hash_size))
    hash_keys  = ""
    hash_index = 0

    !------------------------------------------------------------
    ! Read animal IDs and insert them into the hash table
    !-----------------------------------------------------
    rewind(unit_input)
    read(unit_input, '(A)') csv_line
    idx = 0
    do
        read(unit_input, '(A)', iostat=io_status) csv_line
        if (io_status /= 0) exit
        if (len_trim(csv_line) == 0) cycle
        idx = idx + 1
        call split_csv_line(csv_line, animal_str, sire_str, dam_str)
        animal_ids(idx) = animal_str
        call insert_into_hash(animal_str, idx)
    end do

    !------------------------------------------------------
    ! Map sire and dam IDs to integer
    !------------------------------------------------------------
    rewind(unit_input)
    read(unit_input, '(A)') csv_line
    idx = 0
    do
        read(unit_input, '(A)', iostat=io_status) csv_line
        if (io_status /= 0) exit
        if (len_trim(csv_line) == 0) cycle
        idx = idx + 1
        call split_csv_line(csv_line, animal_str, sire_str, dam_str)

        sire_idx = search_in_hash(sire_str)
        dam_idx  = search_in_hash(dam_str)
        sire_index(idx) = sire_idx
        dam_index(idx)  = dam_idx

        if (sire_idx /= 0 .and. dam_idx /= 0) then
            mendelian_inv(idx) = 1.0_dp / 0.50_dp
        else if (sire_idx /= 0 .or. dam_idx /= 0) then
            mendelian_inv(idx) = 1.0_dp / 0.75_dp
        else
            mendelian_inv(idx) = 1.0_dp
        end if
    end do
    close(unit_input)

    !-------------------------------------------------------
    ! Build and save dense NRM when total animals less than 100
    !------------------------------------------------------------
    if (total_animals <= 100) then
        allocate(nrm_matrix(total_animals, total_animals))
        
        allocate(ainv_matrix(total_animals, total_animals))
        call build_dense_matrices(total_animals, sire_index, dam_index, mendelian_inv, nrm_matrix, ainv_matrix)

        open(newunit=unit_nrm, file=trim(dense_nrm_file), status='replace')
        write(unit_nrm, '(A)', advance='no') "Animal_ID"
        do idx = 1, total_animals
            write(unit_nrm, '(",",A)', advance='no') trim(animal_ids(idx))
        end do
        write(unit_nrm, *)

        do idx = 1, total_animals
            write(unit_nrm, '(A)', advance='no') trim(animal_ids(idx))
            do curr_col = 1, total_animals
                write(unit_nrm, '(",",F10.6)', advance='no') nrm_matrix(idx, curr_col)
            end do
            write(unit_nrm, *)
        end do
        close(unit_nrm)
        print *, "Dense NRM saved to: ", trim(dense_nrm_file)

        if (total_animals <= 20) then
            print *, "Relationship Matrix (A):"
            do idx = 1, total_animals
                write(*, '(*(F8.3))') nrm_matrix(idx, :)
            end do
            print *, "Inverse Matrix (A^-1):"
            do idx = 1, total_animals
                write(*, '(*(F8.3))') ainv_matrix(idx, :)
            end do
        end if
    end if

    !-------------------------------------------------------
    ! Write initial inverse using Hendersons rules
    !------------------------------------------------------------
    open(newunit=unit_triplet, file=trim(triplet_file), status='replace')
    do idx = 1, total_animals
    
        alpha= mendelian_inv(idx)
        
        sire_idx = sire_index(idx)
        
        dam_idx = dam_index(idx)

        call write_triplet(unit_triplet, idx, idx, alpha)
        if (sire_idx /= 0) then
            call write_triplet(unit_triplet, sire_idx, sire_idx,  0.25_dp * alpha)
            
            call write_triplet(unit_triplet, idx,sire_idx, -0.50_dp * alpha)
            call write_triplet(unit_triplet, sire_idx, idx,  -0.50_dp * alpha)
        end if
        if (dam_idx /= 0) then
            call write_triplet(unit_triplet, dam_idx, dam_idx,  0.25_dp * alpha)
            call write_triplet(unit_triplet, idx, dam_idx, -0.50_dp * alpha)

            
            call write_triplet(unit_triplet, dam_idx, idx,  -0.50_dp * alpha)
        end if
        if (sire_idx /= 0 .and. dam_idx /= 0) then
            call write_triplet(unit_triplet, sire_idx, dam_idx,0.25_dp * alpha)
            
            call write_triplet(unit_triplet, dam_idx,  sire_idx, 0.25_dp * alpha)
        end if
    end do
    close(unit_triplet)

    !--------------------------------------------------------
    ! Sort triplets by row and column using PowerShell
    !------------------------------------------------------------

    
    
    print *, "Sorting triplets..."
    sort_command = 'powershell -Command "Get-Content ''' // trim(triplet_file) // &
                   ''' | Sort-Object { [int]($_ -split '','')[0] }, { [int]($_ -split '','')[1] } | Set-Content ''' // &
                   trim(sorted_file) // '''"'
    call execute_command_line(trim(sort_command), wait=.true.)
    !------------------------------------------------------
    !  Merge duplicate
    !------------------------------------------------------------
    
    open(newunit=unit_sorted, file=trim(sorted_file), status='old', iostat=io_status)
    if (io_status /= 0) stop "Error: Cannot open sorted file."
    
    open(newunit=unit_final, file=trim(final_ainv_file), status='replace')

    read(unit_sorted, *, iostat=io_status) prev_row, prev_col, merged_sum
    if (io_status /= 0) stop "Error: Sorted file is empty."

    do
        read(unit_sorted, *, iostat=io_status) curr_row, curr_col, curr_val
        if (io_status /= 0) exit
        if (curr_row == prev_row .and. curr_col == prev_col) then
            merged_sum = merged_sum + curr_val
        else
            call write_triplet(unit_final, prev_row, prev_col, merged_sum)
            prev_row = curr_row
            prev_col= curr_col
            merged_sum = curr_val
        end if
    end do
    call write_triplet(unit_final, prev_row, prev_col, merged_sum)

    close(unit_sorted)
    
    close(unit_final)
    print *, "Done! Final Ainv saved to: ", trim(final_ainv_file)

contains

    !---------------------
    ! Split a CSV line by ,
    !-----------------------------------
    
    subroutine split_csv_line(raw_line, animal_col, sire_col, dam_col)
        character(len=*), intent(in) :: raw_line
        
        character(len=id_len), intent(out) :: animal_col, sire_col, dam_col
        integer :: first_comma, second_comma

        animal_col = ""; sire_col = ""; dam_col = ""
        first_comma = index(raw_line, ',')
        if (first_comma == 0) then
            animal_col = adjustl(raw_line)
            return
        end if
        animal_col = adjustl(raw_line(1:first_comma-1))

        second_comma = index(raw_line(first_comma+1:), ',')
        if (second_comma == 0) then
        
            sire_col = adjustl(raw_line(first_comma+1:))
            return
        end if
        second_comma = first_comma + second_comma
        
        sire_col = adjustl(raw_line(first_comma+1:second_comma-1))
        dam_col  = adjustl(raw_line(second_comma+1:))
    end subroutine split_csv_line

    !------------------------------------------
    ! Write a single triplet to a CSV file
    !------------------------------------------------------------
    subroutine write_triplet(file_unit, row_num, col_num, cell_val)
        integer, intent(in) :: file_unit, row_num, col_num
        real(dp), intent(in) :: cell_val
        write(file_unit, '(I0,",",I0,",",F14.8)') row_num, col_num, cell_val
    end subroutine write_triplet

    !-----------------------------------------------------------
    ! Compute an overflowsafe hash slot for an animal ID string
    !------------------------------------------------------------
    integer function compute_hash(key_str)
        character(len=*), intent(in) :: key_str
        integer :: char_pos, hash_code
        hash_code = 0
        do char_pos= 1, len_trim(key_str)
        
            hash_code =mod(hash_code * 31 + ichar(key_str(char_pos:char_pos)), hash_size)
        end do
        
        compute_hash = mod(abs(hash_code), hash_size) + 1
    end function compute_hash

    !------------------------------------------------------------
    ! Insert an animal ID and its int index into the hash table
    !----------------------------------------------------------
    
    subroutine insert_into_hash(key_str, animal_idx)
        character(len=*), intent(in) ::key_str
        
        integer, intent(in) :: animal_idx
        integer :: slot
        slot = compute_hash(key_str)
        do
            if (hash_keys(slot) == "") then
                hash_keys(slot)= key_str
                hash_index(slot) = animal_idx
                return
            end if
            slot= mod(slot, hash_size) + 1
        end do
    end subroutine insert_into_hash

    !------------------------------------------------------------
    ! Look up an anml ID in the hash table and return its idx
    !-------------------------------------------------------
    integer function search_in_hash(key_str)
    
        character(len=*), intent(in) :: key_str
        
        integer :: slot, start_slot
        if (key_str == "0" .or. key_str == "") then
            search_in_hash = 0
            return
        end if
        slot = compute_hash(key_str)
        start_slot = slot
        do
            if (hash_keys(slot)==key_str) then
                search_in_hash = hash_index(slot)
                
                return
                
            else if (hash_keys(slot) == "") then
                search_in_hash = 0
                return
            end if
            slot = mod(slot, hash_size) + 1
            if (slot == start_slot) exit
        end do
        search_in_hash = 0
    end function search_in_hash

    !--------------------------------------------------------
    ! Build dense NRM and inverse for small pdg
    !------------------------------------------------------------
    subroutine build_dense_matrices(num_animals, sire_list, dam_list, mendelian_inv, nrm_mat, ainv_mat)
    
        integer, intent(in) :: num_animals, sire_list(num_animals), dam_list(num_animals)
        real(dp), intent(in) :: mendelian_inv(num_animals)
        real(dp), intent(out) :: nrm_mat(num_animals, num_animals), ainv_mat(num_animals, num_animals)
        integer :: row_i,col_j, sire_id, dam_id
        real(dp) :: alpha

        nrm_mat= 0.0_dp
        ainv_mat = 0.0_dp

        do row_i = 1, num_animals
        
            sire_id  = sire_list(row_i)
            dam_id= dam_list(row_i)
            alpha= mendelian_inv(row_i)

            !----------------------------------------------
            ! Compute Numerator Rln Matrix
            !-------------------------------------------------------
            do col_j = 1, row_i - 1
                if (sire_id /= 0) nrm_mat(row_i, col_j) =nrm_mat(row_i, col_j) + 0.5_dp* nrm_mat(sire_id, col_j)
                if (dam_id /= 0)  nrm_mat(row_i, col_j) = nrm_mat(row_i, col_j) + 0.5_dp * nrm_mat(dam_id, col_j)
                nrm_mat(col_j, row_i) = nrm_mat(row_i, col_j)
            end do
            if (sire_id /= 0 .and. dam_id /= 0) then
                nrm_mat(row_i, row_i) = 1.0_dp + 0.5_dp * nrm_mat(sire_id, dam_id)
            else
                nrm_mat(row_i, row_i) = 1.0_dp
            end if

            !------------------------------------------------------------
            ! Compute Inverse Rln Matrix
            !---------------------------------------------------------
            ainv_mat(row_i, row_i) = ainv_mat(row_i, row_i) + alpha
            if (sire_id /= 0) then
                ainv_mat(row_i, sire_id)= ainv_mat(row_i, sire_id)   - 0.50_dp * alpha
                
                ainv_mat(sire_id, row_i) = ainv_mat(sire_id, row_i) - 0.50_dp * alpha
                ainv_mat(sire_id, sire_id) = ainv_mat(sire_id, sire_id) + 0.25_dp * alpha
            end if
            if (dam_id /= 0) then
                ainv_mat(row_i, dam_id)= ainv_mat(row_i, dam_id)  - 0.50_dp * alpha
                ainv_mat(dam_id, row_i) = ainv_mat(dam_id, row_i)   - 0.50_dp * alpha
                
                ainv_mat(dam_id, dam_id) = ainv_mat(dam_id, dam_id) + 0.25_dp * alpha
            end if
            if (sire_id /= 0 .and. dam_id /= 0) then
                ainv_mat(sire_id, dam_id)= ainv_mat(sire_id, dam_id) +0.25_dp * alpha
                ainv_mat(dam_id, sire_id) = ainv_mat(dam_id, sire_id) + 0.25_dp * alpha
            end if
        end do
    end subroutine build_dense_matrices

end program hadeeul_nrm_tools
