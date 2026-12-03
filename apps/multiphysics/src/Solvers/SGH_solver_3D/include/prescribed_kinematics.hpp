/**********************************************************************************************
� 2020. Triad National Security, LLC. All rights reserved.
This program was produced under U.S. Government contract 89233218CNA000001 for Los Alamos
National Laboratory (LANL), which is operated by Triad National Security, LLC for the U.S.
Department of Energy/National Nuclear Security Administration. All rights in the program are
reserved by Triad National Security, LLC, and the U.S. Department of Energy/National Nuclear
Security Administration. The Government is granted for itself and others acting on its behalf a
nonexclusive, paid-up, irrevocable worldwide license in this material to reproduce, prepare
derivative works, distribute copies to the public, perform publicly and display publicly, and
to permit others to do so.
This program is open source under the BSD-3 License.
Redistribution and use in source and binary forms, with or without modification, are permitted
provided that the following conditions are met:
1.  Redistributions of source code must retain the above copyright notice, this list of
conditions and the following disclaimer.
2.  Redistributions in binary form must reproduce the above copyright notice, this list of
conditions and the following disclaimer in the documentation and/or other materials
provided with the distribution.
3.  Neither the name of the copyright holder nor the names of its contributors may be used
to endorse or promote products derived from this software without specific prior
written permission.
THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR
CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR
OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF
ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
**********************************************************************************************/

#ifndef PRESCRIBED_KINEMATICS_H
#define PRESCRIBED_KINEMATICS_H

#include "matar.h"
#include "ELEMENTS.h"
#include "state.hpp"
#include <cmath>

namespace PrescribedKinematics
{

/////////////////////////////////////////////////////////////////////////////
///
/// \fn rotation_matrix_y
///
/// \brief Rotation matrix about y-axis (x2)
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
void rotation_matrix_y(real_t angle, real_t R[3][3]) {
    real_t c = Kokkos::cos(angle);
    real_t s = Kokkos::sin(angle);
    R[0][0] = c;   R[0][1] = 0.0; R[0][2] = s;
    R[1][0] = 0.0; R[1][1] = 1.0; R[1][2] = 0.0;
    R[2][0] = -s;  R[2][1] = 0.0; R[2][2] = c;
}

/////////////////////////////////////////////////////////////////////////////
///
/// \fn rotation_matrix_z
///
/// \brief Rotation matrix about z-axis (x3)
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
void rotation_matrix_z(real_t angle, real_t R[3][3]) {
    real_t c = Kokkos::cos(angle);
    real_t s = Kokkos::sin(angle);
    R[0][0] = c;   R[0][1] = -s;  R[0][2] = 0.0;
    R[1][0] = s;   R[1][1] = c;   R[1][2] = 0.0;
    R[2][0] = 0.0; R[2][1] = 0.0; R[2][2] = 1.0;
}

/////////////////////////////////////////////////////////////////////////////
///
/// \fn mat_mult_3x3
///
/// \brief Multiply two 3x3 matrices: C = A * B; used for computing rotations
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
void mat_mult_3x3(const real_t A[3][3], const real_t B[3][3], real_t C[3][3]) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            C[i][j] = 0.0;
            for (int k = 0; k < 3; ++k) {
                C[i][j] += A[i][k] * B[k][j];
            }
        }
    }
}

/////////////////////////////////////////////////////////////////////////////
///
/// \fn prescribe_kinematics
///
/// \brief B-side nodes open along the rotated normal n(t) by
///        s(t) = cz_opening_rate * t + cz_opening_beta * t^2
///        reorientation test:          cz_opening_beta = 0 (constant opening rate)
///        variable opening rate test:  omega_y = omega_z = 0, cz_opening_rate = 0, cz_opening_beta = beta
///
/////////////////////////////////////////////////////////////////////////////
inline void prescribe_kinematics(
    const swage::Mesh_t& mesh,
    State_t& State,
    const CArrayKokkos<real_t>& initial_coords,
    const CArrayKokkos<int>&    cz_b_side_flag,
    real_t time_value,
    real_t dt_stage,
    real_t omega_y,
    real_t omega_z,
    real_t cz_opening_rate,
    real_t cz_opening_beta)
{
    // compute scalar values on host
    const real_t angle_y_t   = omega_y * time_value;
    const real_t angle_z_t   = omega_z * time_value;
    const real_t angle_y_tdt = omega_y * (time_value + dt_stage);
    const real_t angle_z_tdt = omega_z * (time_value + dt_stage);
    const real_t s_t   = cz_opening_rate * time_value
                       + cz_opening_beta * time_value * time_value;
    const real_t s_tdt = cz_opening_rate * (time_value + dt_stage)
                       + cz_opening_beta * (time_value + dt_stage) * (time_value + dt_stage);

    FOR_ALL(node_gid, 0, mesh.num_nodes, {
        // declare rotation matrices as thread local storage
        real_t Ry_t[3][3];
        real_t Rz_t[3][3];
        real_t R_t[3][3];
        real_t Ry_tdt[3][3];
        real_t Rz_tdt[3][3];
        real_t R_tdt[3][3];

        // compute rotation matrices at time t
        rotation_matrix_y(angle_y_t,   Ry_t);
        rotation_matrix_z(angle_z_t,   Rz_t);
        mat_mult_3x3(Rz_t, Ry_t, R_t);

        // compute rotation matrices at time t+dt
        rotation_matrix_y(angle_y_tdt, Ry_tdt);
        rotation_matrix_z(angle_z_tdt, Rz_tdt);
        mat_mult_3x3(Rz_tdt, Ry_tdt, R_tdt);

        // normal vector n(t) (defines the cohesive zone normal direction in the current configuration)
        // n(t) = R(t)*[1,0,0] => column 0
        real_t n_t[3];
        n_t[0] = R_t[0][0];
        n_t[1] = R_t[1][0];
        n_t[2] = R_t[2][0];

        // normal vector n(t+dt)
        real_t n_tdt[3];
        n_tdt[0] = R_tdt[0][0];
        n_tdt[1] = R_tdt[1][0];
        n_tdt[2] = R_tdt[2][0];

        // initial (reference) coordinates for this node
        const real_t Xx = initial_coords(node_gid,0);
        const real_t Xy = initial_coords(node_gid,1);
        const real_t Xz = initial_coords(node_gid,2);

        // compute current position 
        // x(t) = R(t)*X0
        real_t xt   = R_t[0][0]*Xx + R_t[0][1]*Xy + R_t[0][2]*Xz;
        real_t yt   = R_t[1][0]*Xx + R_t[1][1]*Xy + R_t[1][2]*Xz;
        real_t zt   = R_t[2][0]*Xx + R_t[2][1]*Xy + R_t[2][2]*Xz;

        // compute position at t+dt
        // x(t+dt_stage) = R(t+dt_stage)*X0
        real_t xtdt = R_tdt[0][0]*Xx + R_tdt[0][1]*Xy + R_tdt[0][2]*Xz;
        real_t ytdt = R_tdt[1][0]*Xx + R_tdt[1][1]*Xy + R_tdt[1][2]*Xz;
        real_t ztdt = R_tdt[2][0]*Xx + R_tdt[2][1]*Xy + R_tdt[2][2]*Xz;

        // Add opening displacement for B-side nodes
        if (cz_b_side_flag(node_gid)) {
            xt   += s_t   * n_t[0];
            yt   += s_t   * n_t[1];
            zt   += s_t   * n_t[2];
            xtdt += s_tdt * n_tdt[0];
            ytdt += s_tdt * n_tdt[1]; 
            ztdt += s_tdt * n_tdt[2];
        }

        // update nodal coordinates
        State.node.coords(node_gid,0) = xt;
        State.node.coords(node_gid,1) = yt;
        State.node.coords(node_gid,2) = zt;

        // compute velocity via finite difference 
        // v = (x(t+dt) - x(t)) / dt_stage
        State.node.vel(node_gid,0) = (xtdt - xt) / dt_stage;
        State.node.vel(node_gid,1) = (ytdt - yt) / dt_stage;
        State.node.vel(node_gid,2) = (ztdt - zt) / dt_stage;
    }); // end FOR_ALL

    Kokkos::fence();
}

} // end namespace PrescribedKinematics

#endif // PRESCRIBED_KINEMATICS_H
