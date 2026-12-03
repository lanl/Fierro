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
#ifndef FIERRO_BC_H
#define FIERRO_BC_H

#include "solver_inputs.hpp"

// #include "matar.h"
// #include "unstructured_mesh.hpp"
#include "ELEMENTS.h"

#include <map>

namespace boundary_conditions
{
// supported surface geometry for boundary conditions
enum BdyTag
{
    xPlane = 0,     // tag an x-plane
    yPlane = 1,     // tag a y-plane
    zPlane = 2,     // tag a z-plane
    cylinder = 3,   // tag a cylindrical surface
    sphere = 4,     // tag a spherical volume
    global = 5,     // tag the full boundary (used by contact or fracture)
    cone = 6,       // tag a conical volume
    box = 7         // tag a hexahedral volume
};
// future options
//     read_file = 5   // read from a file currently unsupported

// types of boundary conditions
enum BCVelocityModels
{
    noVelocityBC = 0,
    constantVelocityBC = 1,
    timeVaryingVelocityBC = 2,
    reflectedVelocityBC = 3,
    zeroVelocityBC = 4,
    userDefinedVelocityBC = 5,
    pistonVelocityBC = 6,
    rollerVelocityBC = 7
};

enum BCDisplacementModels
{
    noDisplacementBC = 0,
    totalDisplacementBC = 1,
    reflectedDisplacementBC = 2,
    fixedDisplacementBC = 3,
    userDefinedDisplacementBC = 4,
    pistonDisplacementBC = 5,
    rollerDisplacementBC = 6,
    cyclicDisplacementBC = 7
};

// types of temperature boundary conditions
enum BCTemperatureModels
{
    noTemperatureBC = 0,
    constantTemperatureBC = 1,
    convectionTemperatureBC = 2,
    radiationTemperatureBC = 3,
    //timeVaryingTemperatureBC = 2,
    //adiabaticBC = 3,
    //userDefinedTemperatureBC = 4
};

enum BCStressModels
{
    noStressBC = 0,
    constantStressBC = 1,
    timeVaryingStressBC = 2,
    userDefinedStressBC = 3,
    globalContact = 4,
    preloadContact = 5,
    fractureStressBC = 6
};

enum BCQstatxStressModels
{
    noQstatxStressBC = 0,
    uniformQstatxStressBC = 1,
    linearQstatxStressBC = 2,
    cyclicQstatxStressBC = 3,
    userDefinedQstatxStressBC = 4,
    uniformPressureQstatxStressBC = 5,
    globalContactQstatxStressBC = 6,
};                  

enum BCFcnLocation
{
    host = 0,
    device = 1
};


} // end of boundary conditions namespace

extern std::map<std::string, boundary_conditions::BdyTag> bc_surface_map;
// future options
//     { "read_file", boundary_conditions::read_file }
    

// Velocity models
extern std::map<std::string, boundary_conditions::BCVelocityModels> bc_velocity_model_map;


// Displacement models
extern std::map<std::string, boundary_conditions::BCDisplacementModels> bc_displacement_model_map;


// Temperature models
extern std::map<std::string, boundary_conditions::BCTemperatureModels> bc_temperature_model_map;

extern std::map<std::string, boundary_conditions::BCStressModels> bc_stress_model_map;

extern std::map<std::string, boundary_conditions::BCQstatxStressModels> bc_qstatx_stress_model_map;


extern std::map<std::string, boundary_conditions::BCFcnLocation> bc_location_map;

/////////////////////////////////////////////////////////////////////////////
///
/// \struct BoundaryConditionSetup_t
///
/// \brief The boundary condition routines to setup the simulation
///
/////////////////////////////////////////////////////////////////////////////
struct BoundaryConditionSetup_t
{
    boundary_conditions::BdyTag surface;         ///< Geometry boundary condition is applied to, e.g., sphere, plane
    real_t origin[3] = { 0.0, 0.0, 0.0 };        ///< origin of surface being tagged, e.g., sphere or cylinder surface
    real_t value     = 0.0;                      ///< value = position, radius, etc. defining the surface geometric shape
    real_t tolerance = mtr::prec::fmax((real_t)1.0e-7, (real_t)10 * mtr::prec::epsilon<real_t>());  ///< tolerance for tagging a boundary surface (never below real_t resolution)
    real_t direction[3] = {0.0, 0.0, 1.0 };      ///< direction for orientable bdytag options (cylinder, cone)
    real_t height    = 0.0;                     ///< height for cone and cylinder
    real_t edge_lengths[3] = { 0.0, 0.0, 0.0 };  ///< edge lengths box

}; // end boundary condition setup

/////////////////////////////////////////////////////////////////////////////
///
/// \struct BoundaryConditionEnums_t
///
/// \brief Stores boundary condition settings
///
/////////////////////////////////////////////////////////////////////////////
struct BoundaryConditionEnums_t
{
    solver_input::method solver = solver_input::NONE; ///< Numerical solver method

    // BC model for velocity
    boundary_conditions::BCVelocityModels BCVelocityModel = boundary_conditions::noVelocityBC;    ///< Type of velocity boundary condition

    // BC model for Displacement
    boundary_conditions::BCDisplacementModels BCDisplacementModel = boundary_conditions::noDisplacementBC;    ///< Type of displacement boundary condition

    // BC model for temperature
    boundary_conditions::BCTemperatureModels BCTemperatureModel = boundary_conditions::noTemperatureBC;    ///< Type of temperature boundary condition
    
    // BC model for stress
    boundary_conditions::BCStressModels BCStressModel = boundary_conditions::noStressBC;    ///< Type of stress boundary condition

    // BC model for quasi static stress
    boundary_conditions::BCQstatxStressModels BCQstatxStressModel = boundary_conditions::noQstatxStressBC;    ///< Type of stress boundary condition
    
    boundary_conditions::BCFcnLocation Location = boundary_conditions::device; // host or device BC function
}; // end boundary condition enums

/////////////////////////////////////////////////////////////////////////////
///
/// \struct BoundaryConditionFunctions_t
///
/// \brief The boundary condition routines on the device
///
/////////////////////////////////////////////////////////////////////////////
struct BoundaryConditionFunctions_t
{
    // function pointer for velocity BC's
    void (*velocity) (const swage::Mesh_t& mesh,
        const DCArrayKokkos<BoundaryConditionEnums_t>& BoundaryConditionEnums,
        const RaggedRightArrayKokkos<real_t>& vel_bc_global_vars,
        const DCArrayKokkos<real_t>& bc_state_vars,
        const MPICArrayKokkos<real_t>& node_vel,
        const real_t time_value,
        const size_t rk_stage,
        const size_t bdy_node_gid,
        const size_t bdy_set) = NULL;

    // function pointer for displacement BC's
    // constrained_dof(node_gid, dir) is set to true for every dof the BC prescribes, and
    // displacement_step(node_gid, dir) is set to the prescribed displacement increment
    void (*displacement) (const swage::Mesh_t& mesh,
        const DCArrayKokkos<BoundaryConditionEnums_t>& BoundaryConditionEnums,
        const RaggedRightArrayKokkos<real_t>& disp_bc_global_vars,
        const DCArrayKokkos<real_t>& bc_state_vars,
        const CArrayKokkos<bool>& constrained_dof,
        const CArrayKokkos<real_t>& displacement_step,
        const real_t dt,
        const real_t time_value,
        const real_t time_start,
        const real_t time_end,
        const size_t bdy_node_gid,
        const size_t bdy_set) = NULL;

    // function pointer for temperature BC's
    void (*temperature) (const swage::Mesh_t& mesh,
        const DCArrayKokkos<BoundaryConditionEnums_t>& BoundaryConditionEnums,
        const RaggedRightArrayKokkos<real_t>& temp_bc_global_vars,
        const DCArrayKokkos<real_t>& bc_state_vars,
        const MPICArrayKokkos<real_t>& node_temp,
        const real_t time_value,
        const size_t rk_stage,
        const size_t bdy_node_gid,
        const size_t bdy_set) = NULL;

    // Function pointer to heat flux BCs
    void (*heat_flux) (const swage::Mesh_t& mesh,
        const DCArrayKokkos<BoundaryConditionEnums_t>& BoundaryConditionEnums,
        const RaggedRightArrayKokkos<real_t>& heat_flux_bc_global_vars,
        const DCArrayKokkos<real_t>& bc_state_vars,
        const MPICArrayKokkos<real_t>& node_temp,
        const real_t time_value,
        const size_t rk_stage,
        const size_t bdy_node_gid,
        const size_t bdy_set) = NULL;


    // function pointer for stress BC's
    void (*stress) (const swage::Mesh_t& mesh,
        const DCArrayKokkos<BoundaryConditionEnums_t>& BoundaryConditionEnums,
        const RaggedRightArrayKokkos<real_t>& stress_bc_global_vars,
        const DCArrayKokkos<real_t>& bc_state_vars,
        const ViewCArrayKokkos <real_t>& corner_surf_force,
        const ViewCArrayKokkos <real_t>& corner_surf_normal,
        const real_t time_value,
        const size_t rk_stage,
        const size_t bdy_node_gid,
        const size_t bdy_set) = NULL;

    // function pointer for stress BC's
    void (*qstatx_stress) (const swage::Mesh_t& mesh,
        const DCArrayKokkos<BoundaryConditionEnums_t>& BoundaryConditionEnums,
        const RaggedRightArrayKokkos<real_t>& qstatx_stress_bc_global_vars,
        const DCArrayKokkos<real_t>& bc_state_vars,
        ViewCArrayKokkos <real_t>& traction,
        const ViewCArrayKokkos <real_t>& surf_normal,
        const real_t dt,
        const real_t time_value,
        const real_t time_start,
        const real_t time_end,
        const ViewCArrayKokkos <real_t>& qpt_coords,
        const size_t bdy_set) = NULL;


}; // end boundary condition fcns



/////////////////////////////////////////////////////////////////////////////
///
/// \struct BoundaryCondition_t
///
/// \brief A container to hold boundary condition information
///
/////////////////////////////////////////////////////////////////////////////
struct BoundaryCondition_t
{
    size_t num_bcs; // the number of boundary conditions

    // boolean for whether fracture should occur
    bool allow_fracture = false; 
    // boolean for whether contact should occur
    bool allow_contact = false;
    bool allow_preload = false;
    // contact iteration variables
    size_t contact_max_local_iter = 500;
    size_t contact_max_global_iter = 100;

    // making a psuedo dual ragged right
    DCArrayKokkos<size_t> vel_bdy_sets_in_solver;     // (solver_id, bc_lid)
    DCArrayKokkos<size_t> num_vel_bdy_sets_in_solver; // (solver_id)

    // making a psuedo dual ragged right
    DCArrayKokkos<size_t> disp_bdy_sets_in_solver;     // (solver_id, bc_lid)
    DCArrayKokkos<size_t> num_disp_bdy_sets_in_solver; // (solver_id)

    DCArrayKokkos<size_t> stress_bdy_sets_in_solver;     // (solver_id, bc_lid)
    DCArrayKokkos<size_t> num_stress_bdy_sets_in_solver; // (solver_id)

    DCArrayKokkos<size_t> qstatx_stress_bdy_sets_in_solver;     // (solver_id, bc_lid)
    DCArrayKokkos<size_t> num_qstatx_stress_bdy_sets_in_solver; // (solver_id)

    // keep adding ragged storage for the other BC models -- temp, displacement, etc.
    DCArrayKokkos<size_t> temperature_bdy_sets_in_solver;     // (solver_id, lids)
    DCArrayKokkos<size_t> num_temperature_bdy_sets_in_solver; // (solver_id)


    CArray<bool> is_node; // var to decide to tag surfaces or nodes, accessed using (bc_id)
    CArrayKokkos<BoundaryConditionSetup_t> BoundaryConditionSetup;  // vars to setup the bcs, accessed using (bc_id)

    // device functions and associated data
    CArrayKokkos<BoundaryConditionFunctions_t> BoundaryConditionFunctions; // struct with function pointers, accessed using (bc_id)

    // note: host functions are launched via enums

    // enums to select BC capabilities, some enums are needed on the host side and device side
    DCArrayKokkos<BoundaryConditionEnums_t> BoundaryConditionEnums;  // accessed using (bc_id)


    // global variables for velocity boundary condition models
    RaggedRightArrayKokkos<real_t> velocity_bc_global_vars;  // (bc_id, vars...)
    CArrayKokkos<size_t> num_velocity_bc_global_vars;

    // global variables for displacement boundary condition models
    RaggedRightArrayKokkos<real_t> displacement_bc_global_vars;  // (bc_id, vars...)
    CArrayKokkos<size_t> num_displacement_bc_global_vars;

    // global variables for stress boundary condition models
    RaggedRightArrayKokkos<real_t> stress_bc_global_vars;  // (bc_id, vars...)
    CArrayKokkos<size_t> num_stress_bc_global_vars;

    // global variables for qstatx stress boundary condition models
    RaggedRightArrayKokkos<real_t> qstatx_stress_bc_global_vars;  // (bc_id, vars...)
    CArrayKokkos<size_t> num_qstatx_stress_bc_global_vars;

    // global variables for temperature boundary condition models
    RaggedRightArrayKokkos<real_t> temperature_bc_global_vars;
    CArrayKokkos<size_t> num_temperature_bc_global_vars;

    // state variables for boundary conditions
    DCArrayKokkos<real_t> bc_state_vars;

    // the boundary condition id for the fracture stress BC, -1 if none set (debugging aid)
    int fracture_bc_id = -1; 
}; // end boundary conditions

// -------------------------------------
// valid inputs for boundary conditions
// -------------------------------------
extern std::vector<std::string> str_bc_inps;

// subfields under surface
extern std::vector<std::string> str_bc_surface_inps;

// subfields under node
extern std::vector<std::string> str_bc_node_inps;

// ----------------------------------
// required inputs for boundary condition options
// ----------------------------------
extern std::vector<std::string> bc_required_inps;
extern std::vector<std::string> bc_surface_required_inps;
extern std::vector<std::string> bc_node_required_inps;

#endif // end Header Guard
