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

#ifndef BOUNDARY_VEL_USER_DEFINED_H
#define BOUNDARY_VEL_USER_DEFINED_H

#include "boundary_conditions.hpp"

struct BoundaryConditionEnums_t;

/////////////////////////////////////////////////////////////////////////////
///
/// \fn Boundary velocity is user defined
///
/// \brief This is a function to set the velocity based on user implementation
///
/// \param Mesh object
/// \param Boundary condition enums to select options
/// \param Boundary condition global variables array
/// \param Boundary condition state variables array
/// \param Node velocity
/// \param Time of the simulation
/// \param Boundary global index for the surface node
/// \param Boundary set local id
///
/////////////////////////////////////////////////////////////////////////////
namespace UserDefinedVelocityBC
{
// add an enum for boundary statevars and global vars

// parameters for fracture reorientation validation test case
enum BCVars {
    reorientation_mode = 0, // flag to turn on/off reorientation testing (1.0 = enabled; 0.0 = disabled)
    omega_y = 1, // rotation about x2
    omega_z = 2, // rotation about x3
    cz_opening_rate = 3, // constant opening rate for cohesive zone nodes
    x_interface = 4, // for B side flagging
    cz_opening_beta = 5, // optional: quadratic opening coefficient beta [cm/us^2], s(t) = cz_opening_rate*t + beta*t^2 (0 if not given)
    num_bc_vars = 6 // total number of parameters
};

KOKKOS_FUNCTION
static void velocity(const swage::Mesh_t& mesh,
    const DCArrayKokkos<BoundaryConditionEnums_t>& BoundaryConditionEnums,
    const RaggedRightArrayKokkos<real_t>& vel_bc_global_vars,
    const DCArrayKokkos<real_t>& bc_state_vars,
    const MPICArrayKokkos<real_t>& node_vel,
    const real_t time_value,
    const size_t rk_stage,
    const size_t bdy_node_gid,
    const size_t bdy_set)
{
    // add user coding here

    // for fracture reorientation validation mode, kinematics are presribed
    // check if reorientation mode is active
    // since UserDefinedVelocityBC data type is RaggedRight <double>,
    // interpret reorienation_mode parameter as true if > 0.5, false otherwise
    const bool reorientation_mode = vel_bc_global_vars(bdy_set, BCVars::reorientation_mode) > (real_t)0.5; // interpret as bool 

    if (reorientation_mode) {
        // do nothing - kinematics handled in the solver
    }
    return;
} // end func
} // end namespace

#endif // end Header Guard