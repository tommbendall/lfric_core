!-----------------------------------------------------------------------------
! (C) Crown copyright 2021 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief   Module contains utility routines for mesh rotation
!> @details The rotations are based on the assumption that the coords in the
!>          unrotated frame of reference are rotated such that the TRUE NORTH
!>          moves to the target_north_pole.
!>
!>          A rotation is described by the target North Pole and a
!>          prime_meridian angle. The mesh is first rotated eastward by
!>          prime_meridian about the unrotated North Pole, and then the North
!>          Pole is moved to its target. A rotation about a target Null Island
!>          can be converted to this form by null_island_to_pole_rotation.
module rotation_mod

  use constants_mod,       only: r_def, i_def, str_def, PI, EPS, &
                                 degrees_to_radians, radians_to_degrees
  use log_mod,             only: log_event, LOG_LEVEL_ERROR
  use coord_transform_mod, only: rebase_longitude_range

  implicit none

  private

  ! Set Parameters for true north pole / null island
  real(r_def), parameter, public :: TRUE_NORTH_POLE_XYZ(3) = &
                                    (/ 0.0_r_def,  0.0_r_def, 1.0_r_def /)
  real(r_def), parameter, public :: TRUE_NORTH_POLE_LL(2)  = &
                                    (/ 0.0_r_def, 90.0_r_def /)
  real(r_def), parameter, public :: TRUE_NULL_ISLAND_LL(2) = &
                                    (/ 0.0_r_def,  0.0_r_def /)

  public :: rotate_mesh_coords
  public :: get_target_north_pole
  public :: get_target_null_island
  public :: null_island_to_pole_rotation
  public :: get_rotated_null_island

  contains
  !-------------------------------------------------------------------------------
  !> @brief   Rotates mesh coordinates
  !> @details Rotates the coordinates to give a new pole.
  !>
  !> The rotation is achieved by rotating about the vector rot_vec and
  !> by an angle alpha_vec. The coordinates are first rotated eastward by
  !> prime_meridian about the true North pole.
  !>
  !> @param[in,out] vert_coords       Array of (lon,lat) coordinates to be rotated
  !> @param[in]     target_north_pole The target north pole (lon,lat) to rotate to.
  !> @param[in]     prime_meridian    Angle of rotation about the true North
  !>                                  pole, applied first (radians).
  !-------------------------------------------------------------------------------
  subroutine rotate_mesh_coords(vert_coords, target_north_pole, prime_meridian)

    use coord_transform_mod, only: xyz2ll, ll2xyz, rodrigues_rotation
    use cross_product_mod,   only: cross_product

    implicit none

    real(r_def), intent(inout) :: vert_coords(:,:)
    real(r_def), intent(in)    :: target_north_pole(2)
    real(r_def), intent(in)    :: prime_meridian

    real(r_def)    :: x_vec(3)     ! Cartesian vector of points
    real(r_def)    :: rot_vec(3)   ! Cartesian axis of rotation
    real(r_def)    :: new_pole(3)  ! Cartesian vector for new pole
    real(r_def)    :: alpha_rot    ! Angle of rotation about rot_vec
    integer(i_def) :: icell, nverts
    real(r_def)    :: rotation_angle

    logical        :: rotate_the_pole    ! To determine if we want a new north
    logical        :: rotate_about_pole  ! To determine if we want to rotate about north
    logical        :: rotate_prime       ! To determine if we want to rotate by prime_meridian

    ! Set up axis of rotation.
    call ll2xyz(target_north_pole(1), &
                target_north_pole(2), &
                new_pole(1),          &
                new_pole(2),          &
                new_pole(3))

    ! Rotate from true north to the new pole.
    rot_vec   = cross_product(true_north_pole_xyz, new_pole)

    alpha_rot = acos(dot_product(true_north_pole_xyz, new_pole) /   &
       sqrt(dot_product(new_pole,   new_pole) *                     &
       dot_product(true_north_pole_xyz, true_north_pole_xyz)))

    ! If angle is less than ~ 0.0001 degrees (i.e. norm2(rot_vec) < 1.e-6)
    ! then don't change the axis.
    rotate_the_pole = .true.
    if (norm2(rot_vec) < 1.e-6_r_def) rotate_the_pole = .false.

    ! The rotation_angle is chosen to from 0 degrees to pole_lon.
    rotation_angle = target_north_pole(1) + PI

    ! If rotation_angle < 0.0001 degrees, then don't rotate.
    rotate_about_pole = .true.
    if (abs(target_north_pole(1)) < 0.0001_r_def) rotate_about_pole = .false.

    ! If prime_meridian is effectively zero, don't rotate.
    rotate_prime = abs(prime_meridian) > EPS

    if (rotate_the_pole .or. rotate_about_pole .or. rotate_prime) then

      nverts = size( vert_coords, dim=2 )

      do icell = 1, nverts

        call ll2xyz(vert_coords(1,icell),         &
                    vert_coords(2,icell),         &
                    x_vec(1), x_vec(2), x_vec(3))

        ! Rotate about the true north pole by the prime meridian angle.
        if (rotate_prime) x_vec = rodrigues_rotation(x_vec, true_north_pole_xyz, &
           prime_meridian)

        ! Next rotate pole to a new longitude - rotate around true_north_pole_xyz by an
        ! rotation_angle.
        if (rotate_about_pole) x_vec = rodrigues_rotation(x_vec, true_north_pole_xyz,  &
           rotation_angle)

        ! Then rotate pole to a new latitude - keep the pole longitude fixed -
        ! rotate about rot_vec by the angle alpha_rot.
        if (rotate_the_pole) x_vec = rodrigues_rotation(x_vec, rot_vec,         &
           alpha_rot)

        ! Convert back to lat, lon and send back to vert_coords.
        call xyz2ll(x_vec(1), x_vec(2), x_vec(3), &
                    vert_coords(1,icell),         &
                    vert_coords(2,icell))

      end do

    end if

  end subroutine rotate_mesh_coords

  !-----------------------------------------------------------------------------
  !> @brief   Return the rotated north pole using the specified centre of the domain
  !> @details Determines the appropriate rotated north pole based on a target
  !>          rotated domain centre (Null Island).  This constrains the
  !>          rotation such that zero longitude coincides with the
  !>          (unrotated) north pole.
  !>          This is done in degrees (i.e. not radians)
  !>          Note that this should always return a pole in the northern
  !>          hemisphere.
  !>
  !> @return    north_pole  Location of target pole as a
  !>                        [longitude, latitude] array.
  !>
  !> @param[in] null_island Location of target centre (Null Island)
  !>                        [longitude, latitude] array.
  !-----------------------------------------------------------------------------
  function get_target_north_pole(null_island)

    implicit none

    real(kind=r_def), intent(in)  :: null_island(2)
    real(kind=r_def) :: north_pole(2)

    real(kind=r_def) :: get_target_north_pole(2)

    ! Set the target pole
    if (null_island(2) > 0.0_r_def) then
      ! If the null island is in the northern hemisphere, then the
      ! target pole will be offset by 180 degrees longitude
      north_pole(1) = 180.0_r_def + null_island(1)
      north_pole(2) = 90.0_r_def - null_island(2)
    else
      ! If the null island is in the southern hemisphere, then the
      ! target pole will in the northern hemisphere, but on the
      ! same line of longitude
      north_pole(1) = null_island(1)
      north_pole(2) = 90.0_r_def + null_island(2)
    end if

    north_pole(1) = rebase_longitude_range( north_pole(1), -180.0_r_def )

    get_target_north_pole = north_pole

  end function get_target_north_pole

  !-----------------------------------------------------------------------------
  !> @brief   Return the rotated null island from the target rotated pole
  !> @details Determines the appropriate rotated null island based on a target
  !>          rotated north pole).
  !>          This is done in degrees (i.e. not radians)
  !>          Note that this requires the input pole to be in the northern
  !>          hemisphere and should always return a null island in the northern
  !>          hemisphere.
  !>
  !> @return    null_island Location of target null island as a
  !>                        [longitude, latitude] array.
  !>
  !> @param[in] north_pole Location of target pole as a
  !>                        [longitude, latitude] array.
  !-----------------------------------------------------------------------------
  function get_target_null_island(north_pole)

    implicit none

    real(kind=r_def), intent(in)  :: north_pole(2)
    real(kind=r_def) :: null_island(2)

    real(kind=r_def) :: get_target_null_island(2)

    ! Set the target pole
    if (north_pole(2) >= 0.0_r_def) then
      ! null island will be offset by 180 degrees longitude
      null_island(1) = north_pole(1) - 180.0_r_def
      null_island(2) = 90.0_r_def - north_pole(2)
    else
      call log_event( "Target pole must be in the Northern Hemisphere", &
         LOG_LEVEL_ERROR )
    end if

    null_island(1) = rebase_longitude_range( null_island(1), -180.0_r_def )

    get_target_null_island = null_island

  end function get_target_null_island
  !-----------------------------------------------------------------------------
  !> @brief   Convert a rotation about a target Null Island to the stored form
  !> @details The mesh is rotated anticlockwise (as seen from outside the sphere)
  !>          by angle_about_null_island about the target Null Island, which
  !>          stays fixed, so the North Pole moves away from the position given
  !>          by get_target_north_pole. This is converted into the form used
  !>          elsewhere: the true North Pole of the mesh and the angle of
  !>          rotation about the unrotated North Pole.
  !>          All angles are in degrees. If angle_about_null_island is zero,
  !>          do not call this routine, as the conversion is only accurate to
  !>          round-off.
  !>
  !> @param[in]  null_island             Target Null Island [lon,lat].
  !> @param[in]  angle_about_null_island Rotation about the Null Island, in the
  !>                                     range [-90,90] so that the pole stays
  !>                                     in the northern hemisphere.
  !> @param[out] north_pole              True North Pole of the mesh [lon,lat].
  !> @param[out] prime_meridian          Rotation about the unrotated North Pole.
  !-----------------------------------------------------------------------------
  subroutine null_island_to_pole_rotation(null_island, angle_about_null_island, &
                                          north_pole, prime_meridian)

    use coord_transform_mod, only: mesh_rotation_matrix, xyz2ll

    implicit none

    real(r_def), intent(in)  :: null_island(2)
    real(r_def), intent(in)  :: angle_about_null_island
    real(r_def), intent(out) :: north_pole(2)
    real(r_def), intent(out) :: prime_meridian

    real(r_def) :: initial_pole(2)
    real(r_def) :: rot_mat(3,3)
    real(r_def) :: rot_x(3,3)
    real(r_def) :: residual(3,3)
    real(r_def) :: angle
    real(r_def) :: lon, lat

    if (abs(angle_about_null_island) > 90.0_r_def) then
      call log_event( "Rotation about the Null Island must be between " // &
         "-90 and 90 degrees", LOG_LEVEL_ERROR )
    end if

    ! Rotation for the unrotated Null Island, with the pole at its default
    initial_pole = get_target_north_pole(null_island)
    rot_mat = mesh_rotation_matrix(degrees_to_radians * initial_pole, 0.0_r_def)

    ! Rotation about the x-axis, which is the (native) Null Island direction
    angle = degrees_to_radians * angle_about_null_island
    rot_x(:,:) = 0.0_r_def
    rot_x(1,1) = 1.0_r_def
    rot_x(2,2) = cos(angle)
    rot_x(2,3) = -sin(angle)
    rot_x(3,2) = sin(angle)
    rot_x(3,3) = cos(angle)

    rot_mat = matmul(rot_mat, rot_x)

    ! True North Pole is the image of the z-axis
    call xyz2ll(rot_mat(1,3), rot_mat(2,3), rot_mat(3,3), lon, lat)
    north_pole(1) = rebase_longitude_range(radians_to_degrees * lon, -180.0_r_def)
    north_pole(2) = radians_to_degrees * lat

    ! What remains after moving the pole is a rotation about the unrotated pole
    residual = matmul(transpose(mesh_rotation_matrix(degrees_to_radians * &
                                  north_pole, 0.0_r_def)), rot_mat)
    prime_meridian = radians_to_degrees * atan2(residual(2,1), residual(1,1))

  end subroutine null_island_to_pole_rotation

  !-----------------------------------------------------------------------------
  !> @brief   Return where the unrotated Null Island ends up
  !> @details Gives the rotated location of the point (0,0) of the unrotated
  !>          mesh, for a rotation of prime_meridian about the unrotated North
  !>          Pole followed by moving the North Pole. This is done in degrees.
  !>
  !> @return    null_island    Location of rotated Null Island [lon,lat].
  !>
  !> @param[in] north_pole     True North Pole of the mesh [lon,lat].
  !> @param[in] prime_meridian Rotation about the unrotated North Pole.
  !-----------------------------------------------------------------------------
  function get_rotated_null_island(north_pole, prime_meridian) &
                                   result(null_island)

    use coord_transform_mod, only: mesh_rotation_matrix, xyz2ll

    implicit none

    real(r_def), intent(in) :: north_pole(2)
    real(r_def), intent(in) :: prime_meridian

    real(r_def) :: null_island(2)

    real(r_def) :: rot_mat(3,3)
    real(r_def) :: lon, lat

    rot_mat = mesh_rotation_matrix(degrees_to_radians * north_pole, &
                                   degrees_to_radians * prime_meridian)

    ! Image of the x-axis (the unrotated Null Island)
    call xyz2ll(rot_mat(1,1), rot_mat(2,1), rot_mat(3,1), lon, lat)
    null_island(1) = rebase_longitude_range(radians_to_degrees * lon, -180.0_r_def)
    null_island(2) = radians_to_degrees * lat

  end function get_rotated_null_island
  !-------------------------------------------------------------------------------

end module rotation_mod
