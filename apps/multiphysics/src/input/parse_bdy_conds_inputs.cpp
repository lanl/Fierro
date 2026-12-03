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
#include <iostream>
#include <sstream>
#include <fstream>
#include <string>
#include <stdio.h>
#include <math.h>
#include <sys/stat.h>
#include <vector>
#include <variant>
#include <algorithm>
#include <map>

#include "string_utils.hpp"

#include "matar.h"
#include "parse_tools.hpp"
#include "parse_bdy_conds_inputs.hpp"

// simulation parameters contains:
//   MeshInput
//   OutputOptions
//   DynamicOptions
//   solver_inputs
//   RegionSetups
//   InitialConditions
#include "simulation_parameters.hpp"

// boundary conditions
#include "boundary_conditions.hpp"

// velocity bc files
#include "constant_velocity_bc.hpp"
#include "no_velocity_bc.hpp"
#include "piston_velocity_bc.hpp"
#include "reflected_velocity_bc.hpp"
#include "time_varying_velocity_bc.hpp"
#include "user_defined_velocity_bc.hpp"
#include "zero_velocity_bc.hpp"

// displacement bc files
#include "no_displacement_bc.hpp"
#include "reflected_displacement_bc.hpp"
#include "user_defined_displacement_bc.hpp"
#include "fixed_displacement_bc.hpp"
#include "total_displacement_bc.hpp"
#include "piston_displacement_bc.hpp"
#include "cyclic_displacement_bc.hpp"


// temperature bc files
#include "constant_temp_bc.hpp"

// stress bc files
#include "constant_stress_bc.hpp"
#include "no_stress_bc.hpp"
#include "time_varying_stress_bc.hpp"
#include "user_defined_stress_bc.hpp"
#include "fracture_stress_bc.hpp"

// quasi static stress bc files
#include "no_quasi_static_stress_bc.hpp"
#include "uniform_quasi_static_stress_bc.hpp"
#include "linear_quasi_static_stress_bc.hpp"
#include "cyclic_quasi_static_stress_bc.hpp"
#include "user_defined_quasi_static_stress_bc.hpp"
#include "uniform_pressure_quasi_static_stress_bc.hpp"
#include "qstatx_global_contact.hpp"




// ==============================================================================
//   Function Definitions
// ==============================================================================



// =================================================================================
//    Parse Boundary Conditions
// =================================================================================
void parse_bcs(Yaml::Node& root, BoundaryCondition_t& BoundaryConditions, const size_t num_solvers)
{

    bool verbose = false; 

    Yaml::Node& bc_yaml = root["boundary_conditions"];

    size_t num_bcs = bc_yaml.Size();

    BoundaryConditions.num_bcs = num_bcs;
    BoundaryConditions.BoundaryConditionSetup = CArrayKokkos <BoundaryConditionSetup_t>(num_bcs, "bc_setup_vars");

    BoundaryConditions.is_node = CArray <bool>(num_bcs);
    BoundaryConditions.is_node.set_values(false);

    // device functions
    BoundaryConditions.BoundaryConditionFunctions = CArrayKokkos <BoundaryConditionFunctions_t>(num_bcs, "bc_fcns");

    // enums to select options with boundary conditions
    BoundaryConditions.BoundaryConditionEnums  = DCArrayKokkos<BoundaryConditionEnums_t> (num_bcs,"bc_enums");  

    // --- BC velocity ---
    // stores the velocity bdy node lists per solver, in the future, this needs to be a DualRaggedRight
    BoundaryConditions.vel_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, num_bcs, "vel_bdy_sets_in_solver");
    BoundaryConditions.disp_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, num_bcs, "disp_bdy_sets_in_solver");
    BoundaryConditions.temperature_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, num_bcs, "temperature_bdy_sets_in_solver");
   
    // this stores the number of vel bdy sets for a solver
    BoundaryConditions.num_vel_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, "num_vel_bdy_sets_in_solver");
    BoundaryConditions.num_disp_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, "num_disp_bdy_sets_in_solver");
    BoundaryConditions.num_temperature_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, "num_temperature_bdy_sets_in_solver");
    
    // set the storage counter to zero
    for(size_t solver_id=0; solver_id<num_solvers; solver_id++){
        BoundaryConditions.num_vel_bdy_sets_in_solver.host(solver_id) = 0;
        BoundaryConditions.num_disp_bdy_sets_in_solver.host(solver_id) = 0;
        BoundaryConditions.num_temperature_bdy_sets_in_solver.host(solver_id) = 0;
    } // end for

    // --- BC stress ---
    // stores the stress bdy node lists per solver, in the future, this needs to be a DualRaggedRight
    BoundaryConditions.stress_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, num_bcs, "stress_bdy_sets_in_solver");  
    // this stores the number of stess bdy sets for a solver
    BoundaryConditions.num_stress_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, "num_stress_bdy_sets_in_solver");   
    // set the storage counter to zero
    for(size_t solver_id=0; solver_id<num_solvers; solver_id++){
        BoundaryConditions.num_stress_bdy_sets_in_solver.host(solver_id) = 0;
    } // end for

    // stores the quasi static stress bdy node lists per solver, in the future, this needs to be a DualRaggedRight
    BoundaryConditions.qstatx_stress_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, num_bcs, "qstatx_stress_bdy_sets_in_solver");  
    // this stores the number of stess bdy sets for a solver
    BoundaryConditions.num_qstatx_stress_bdy_sets_in_solver = DCArrayKokkos<size_t> (num_solvers, "num_qstatx_stress_bdy_sets_in_solver");   
    // set the storage counter to zero
    for(size_t solver_id=0; solver_id<num_solvers; solver_id++){
        BoundaryConditions.num_qstatx_stress_bdy_sets_in_solver.host(solver_id) = 0;
    } // end for


    // temporary arrays for boundary condition variables
    DCArrayKokkos<real_t> tempVelocityBCGlobalVars (num_bcs, 100, "temporary_velocity_bc_global_values");
    DCArrayKokkos<real_t> tempDisplacementBCGlobalVars (num_bcs, 100, "temporary_displacement_bc_global_values");

    DCArrayKokkos<real_t> tempTemperatureBCGlobalVars (num_bcs, 100, "temporary_temperature_bc_global_values");
    DCArrayKokkos<real_t> tempStressBCGlobalVars (num_bcs, 100, "temporary_stress_bc_global_values");
    DCArrayKokkos<real_t> tempQstatxStressBCGlobalVars (num_bcs, 100, "temporary_qstatx_stress_bc_global_values");
    // DCArrayKokkos<real_t> tempHeatFluxBCGlobalVars (num_bcs, 100, "temporary_heat_flux_bc_global_values");
    
    BoundaryConditions.num_velocity_bc_global_vars = CArrayKokkos <size_t>(num_bcs, "BoundaryConditions.num_velocity_bc_global_vars");
    BoundaryConditions.num_displacement_bc_global_vars = CArrayKokkos <size_t>(num_bcs, "BoundaryConditions.num_displacement_bc_global_vars");
    BoundaryConditions.num_temperature_bc_global_vars = CArrayKokkos <size_t>(num_bcs, "BoundaryConditions.num_temperature_bc_global_vars");
    BoundaryConditions.num_stress_bc_global_vars = CArrayKokkos <size_t>(num_bcs, "BoundaryConditions.num_stress_bc_global_vars");
    BoundaryConditions.num_qstatx_stress_bc_global_vars = CArrayKokkos <size_t>(num_bcs, "BoundaryConditions.num_qstatx_stress_bc_global_vars");
    // BoundaryConditions.num_heat_flux_bc_global_vars = CArrayKokkos <size_t>(num_bcs, "BoundaryConditions.num_heat_flux_bc_global_vars"); 

    
    


    // initialize the num of global vars to 0 for all models
    FOR_ALL(bc_id, 0, num_bcs, {
        BoundaryConditions.num_velocity_bc_global_vars(bc_id) = 0;
        BoundaryConditions.num_displacement_bc_global_vars(bc_id) = 0;

        BoundaryConditions.num_temperature_bc_global_vars(bc_id) = 0;
        BoundaryConditions.num_stress_bc_global_vars(bc_id) = 0;
        BoundaryConditions.num_qstatx_stress_bc_global_vars(bc_id) = 0;
        // BoundaryConditions.num_heat_flux_bc_global_vars(bc_id) = 0;
    }); // end parallel for


    // state place holder is here
    BoundaryConditions.bc_state_vars  = DCArrayKokkos<real_t>(num_bcs, 4, "bc_state_values");  // WARNING a place holder

    // loop over the BC specified
    for (size_t bc_id = 0; bc_id < num_bcs; bc_id++) {
        // read the variables names
        Yaml::Node& inps_yaml = bc_yaml[bc_id]["boundary_condition"];

        // get the boundary condition variables names set by the user
        std::vector<std::string> user_str_bc_inps;

        // extract words from the input file and validate they are correct
        validate_inputs(inps_yaml, user_str_bc_inps, str_bc_inps, bc_required_inps);


        // verify the boundary condition block connects to a solver
        // loop over the words in the boundary input definition and find the solver id
        int solver_id = -1;
        for (auto& a_word : user_str_bc_inps) {

            Yaml::Node& inps_yaml = bc_yaml[bc_id]["boundary_condition"][a_word];

            if (a_word.compare("solver_id") == 0) {
                solver_id = bc_yaml[bc_id]["boundary_condition"][a_word].As<int>();

                if (solver_id<0 || solver_id>=num_solvers){
                    std::cout << "ERROR: invalid solver_id specified in the boundary condition definition. Either negative or >= num_solvers" << std::endl;
            
                    throw std::runtime_error("**** Solver_id is out of bounds ****");
                } // end check on m_id range

            } // end id

            // add other checks here...

        } // end loop over all boundary condition inputs

        if (solver_id<0){
            std::cout << "ERROR: solver_id must be specified in the boundary condition definition " << std::endl;
            
            throw std::runtime_error("**** Solver_id is missing ****");
        } // end check on m_id range

        // node tagging cannot be used with stress-type boundary conditions ----
        auto has_word = [&](const char* w) {
            return std::find(user_str_bc_inps.begin(), user_str_bc_inps.end(), w) != user_str_bc_inps.end();
        };

        if (has_word("node") && (has_word("stress_model") || has_word("qstatx_stress_model"))) {
            throw std::runtime_error("**** node tagging is not allowed with stress_model or qstatx_stress_model ****");
        }

        // loop over the words in the boundary condition input definition
        for (auto& a_word : user_str_bc_inps) {
            
            Yaml::Node& inps_yaml = bc_yaml[bc_id]["boundary_condition"][a_word];

            // get solver for this boundary condition
            if (a_word.compare("solver_id") == 0) {
                // do nothing, I already have solver_id since the check above

            } // solver id
            // get boundary condition type
            else if (a_word.compare("velocity_model") == 0) {
                
                // Note: solver_id was retrieved at the top of the bc_id loop

                // find out how many velocity bdy sets have been saved 
                size_t num_saved = BoundaryConditions.num_vel_bdy_sets_in_solver.host(solver_id);
                BoundaryConditions.vel_bdy_sets_in_solver.host(solver_id, num_saved) = bc_id;
                BoundaryConditions.num_vel_bdy_sets_in_solver.host(solver_id) += 1;  // increment saved counter

                std::string velocity_model = bc_yaml[bc_id]["boundary_condition"][a_word].As<std::string>();

                auto map = bc_velocity_model_map; 

                // set the velocity_model
                if (map.find(velocity_model) != map.end()) {
                    auto bc_velocity_model = map[velocity_model];

                    // bc_velocity_model_map[velocity_model] returns enum value, e.g., boundary_conditions::velocity_constant
                    switch(map[velocity_model]){

                        case boundary_conditions::constantVelocityBC :
                            if (verbose) std::cout << "Setting constant velocity bc " << std::endl;
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCVelocityModel = boundary_conditions::constantVelocityBC ;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).velocity = &ConstantVelocityBC::velocity;
                            });
                            break;

                        case boundary_conditions::timeVaryingVelocityBC:
                            if (verbose) std::cout << "Setting time varying velocity bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCVelocityModel = boundary_conditions::timeVaryingVelocityBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).velocity = &TimeVaryingVelocityBC::velocity;
                            });
                            break;
                        
                        case boundary_conditions::reflectedVelocityBC:
                            if (verbose) std::cout << "Setting reflected velocity bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCVelocityModel = boundary_conditions::reflectedVelocityBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).velocity = &ReflectedVelocityBC::velocity;
                            });
                            break;

                        case boundary_conditions::zeroVelocityBC:
                            if (verbose) std::cout << "Setting zero velocity bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCVelocityModel = boundary_conditions::zeroVelocityBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).velocity = &ZeroVelocityBC::velocity;
                            });
                            break;
                        case boundary_conditions::userDefinedVelocityBC:
                            if (verbose) std::cout << "Setting user defined velocity bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCVelocityModel = boundary_conditions::userDefinedVelocityBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).velocity = &UserDefinedVelocityBC::velocity;
                            });
                            break;
                        case boundary_conditions::pistonVelocityBC:
                            if (verbose) std::cout << "Setting piston velocity bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCVelocityModel = boundary_conditions::pistonVelocityBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).velocity = &PistonVelocityBC::velocity;
                            });
                            break;
                        case boundary_conditions::rollerVelocityBC:
                            std::cout << "Setting piston velocity bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCVelocityModel = boundary_conditions::reflectedVelocityBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).velocity = &ReflectedVelocityBC::velocity;
                            });
                            break;                     
                        default:
                            
                            std::cout << "ERROR: invalid velocity boundary condition input: " << velocity_model << std::endl;
                            throw std::runtime_error("**** Velocity BC model Not Understood ****");
                            break;
                        
                    } // end switch

                }
                else{
                    std::cout << "ERROR: invalid boundary condition option input in YAML file: " << velocity_model << std::endl;
                    std::cout << "Valid options are: " << std::endl;

                    for (const auto& pair : map) {
                        std::cout << "\t" << pair.first << std::endl;
                    }

                    throw std::runtime_error("**** Boundary Condition Velocity Model Not Understood ****");
                } // end if
            } // type

            else if (a_word.compare("displacement_model") == 0) {

                // Note: solver_id was retrieved at the top of the bc_id loop

                // find out how many displacement bdy sets have been saved 
                size_t num_saved = BoundaryConditions.num_disp_bdy_sets_in_solver.host(solver_id);
                BoundaryConditions.disp_bdy_sets_in_solver.host(solver_id, num_saved) = bc_id;
                BoundaryConditions.num_disp_bdy_sets_in_solver.host(solver_id) += 1;  // increment saved counter

                std::string displacement_model = bc_yaml[bc_id]["boundary_condition"][a_word].As<std::string>();

                auto map = bc_displacement_model_map; 

                // set the displacement_model
                if (map.find(displacement_model) != map.end()) {
                    auto bc_displacement_model = map[displacement_model];

                    // bc_displacement_model_map[displacement_model] returns enum value, e.g., boundary_conditions::displacement_constant
                    switch(map[displacement_model]){

                        case boundary_conditions::totalDisplacementBC :
                            std::cout << "Setting total displacement bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCDisplacementModel = boundary_conditions::totalDisplacementBC ;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).displacement = &TotalDisplacementBC::displacement;
                            });
                            break;

                        case boundary_conditions::reflectedDisplacementBC:
                            std::cout << "Setting reflected displacement bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCDisplacementModel = boundary_conditions::reflectedDisplacementBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).displacement = &ReflectedDisplacementBC::displacement;
                            });
                            break;

                        case boundary_conditions::fixedDisplacementBC:
                            std::cout << "Setting fixed displacement bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCDisplacementModel = boundary_conditions::fixedDisplacementBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).displacement = &FixedDisplacementBC::displacement;
                            });
                            break;
                        case boundary_conditions::userDefinedDisplacementBC:
                            std::cout << "Setting user defined displacement bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCDisplacementModel = boundary_conditions::userDefinedDisplacementBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).displacement = &UserDefinedDisplacementBC::displacement;
                            });
                            break;
                        case boundary_conditions::pistonDisplacementBC:
                            std::cout << "Setting piston displacement bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCDisplacementModel = boundary_conditions::pistonDisplacementBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).displacement = &PistonDisplacementBC::displacement;
                            });
                            break;
                        case boundary_conditions::rollerDisplacementBC:
                            std::cout << "Setting roller displacement bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCDisplacementModel = boundary_conditions::reflectedDisplacementBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).displacement = &ReflectedDisplacementBC::displacement;
                            });
                            break;
                        case boundary_conditions::cyclicDisplacementBC:
                            std::cout << "Setting cyclic displacement bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCDisplacementModel = boundary_conditions::cyclicDisplacementBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).displacement = &CyclicDisplacementBC::displacement;
                            });
                            break;                   
                        default:

                            std::cout << "ERROR: invalid displacement boundary condition input: " << displacement_model << std::endl;
                            throw std::runtime_error("**** Displacement BC model Not Understood ****");
                            break;

                    } // end switch

                }
                else{
                    std::cout << "ERROR: invalid boundary condition option input in YAML file: " << displacement_model << std::endl;
                    std::cout << "Valid options are: " << std::endl;

                    for (const auto& pair : map) {
                        std::cout << "\t" << pair.first << std::endl;
                    }

                    throw std::runtime_error("**** Boundary Condition Displacement Model Not Understood ****");
                } // end if
            } // type

            else if (a_word.compare("temperature_model") == 0) {
                if (verbose) std::cout << "Inside temperature_model check" << std::endl;

                // Note: solver_id was retrieved at the top of the bc_id loop

                if (verbose) std::cout<<"Solver id = " << solver_id << std::endl;
                if (verbose) std::cout<<"bc_id = " << bc_id << std::endl;

                // find out how many temperature bdy sets have been saved 
                size_t num_saved = BoundaryConditions.num_temperature_bdy_sets_in_solver.host(solver_id);

                BoundaryConditions.temperature_bdy_sets_in_solver.host(solver_id,num_saved) = bc_id;
                BoundaryConditions.num_temperature_bdy_sets_in_solver.host(solver_id) += 1;  // increment saved counter

                std::string temperature_model = bc_yaml[bc_id]["boundary_condition"][a_word].As<std::string>();

                auto map = bc_temperature_model_map; 
                // set the temperature_model
                if (map.find(temperature_model) != map.end()) {
                    auto bc_temperature_model = map[temperature_model];
                    
                    switch(map[temperature_model]){
                        case boundary_conditions::constantTemperatureBC:
                            if (verbose) std::cout << "Setting constant temperature bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCTemperatureModel = boundary_conditions::constantTemperatureBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).temperature = &ConstantTemperatureBC::temperature;
                            });
                            break;

                        case boundary_conditions::convectionTemperatureBC:
                            if (verbose) std::cout << "Setting convection bc " << std::endl;
                            
                            RUN({   
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCTemperatureModel = boundary_conditions::convectionTemperatureBC;
                                // BoundaryConditions.BoundaryConditionFunctions(bc_id).temperature = &ConvectionTemperatureBC::temperature;
                            });
                            break;

                        case boundary_conditions::radiationTemperatureBC:
                            if (verbose) std::cout << "Setting radiation bc " << std::endl;
                            
                            RUN({   
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCTemperatureModel = boundary_conditions::radiationTemperatureBC;
                                // BoundaryConditions.BoundaryConditionFunctions(bc_id).temperature = &RadiationTemperatureBC::temperature;
                            });
                            break;

                        default:
                            std::cout << "ERROR: invalid temperature boundary condition input: " << temperature_model << std::endl;
                            throw std::runtime_error("**** Temperature BC model Not Understood ****");
                            break;
                    }
                }

            }   

            // get boundary condition type
            else if (a_word.compare("stress_model") == 0) {
                
                // Note: solver_id was retrieved at the top of the bc_id loop

                // find out how many stress bdy sets have been saved 
                size_t num_saved = BoundaryConditions.num_stress_bdy_sets_in_solver.host(solver_id);
                BoundaryConditions.stress_bdy_sets_in_solver.host(solver_id, num_saved) = bc_id;
                BoundaryConditions.num_stress_bdy_sets_in_solver.host(solver_id) += 1;  // increment saved counter
                
                std::string stress_model = bc_yaml[bc_id]["boundary_condition"][a_word].As<std::string>();

                auto map = bc_stress_model_map; 

                // set the stress_model
                if (map.find(stress_model) != map.end()) {
                    auto bc_stress_model = map[stress_model];

                    // bc_stress_model_map[stress_model] returns enum value, e.g., boundary_conditions::stress_constant
                    switch(map[stress_model]){

                        case boundary_conditions::constantStressBC :
                            if (verbose) std::cout << "Setting stress bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCStressModel = boundary_conditions::constantStressBC ;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).stress = &ConstantStressBC::stress;
                            });
                            break;

                        case boundary_conditions::timeVaryingStressBC:
                            if (verbose) std::cout << "Setting stress bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCStressModel = boundary_conditions::timeVaryingStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).stress = &TimeVaryingStressBC::stress;
                            });
                            break;

                        case boundary_conditions::userDefinedStressBC:
                            if (verbose) std::cout << "Setting stress bc " << std::endl;
                            
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCStressModel = boundary_conditions::userDefinedStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).stress = &UserDefinedStressBC::stress;
                            });
                            break;

                        case boundary_conditions::globalContact:
                            if (verbose) std::cout << "Setting contact bc " << std::endl;
                            BoundaryConditions.allow_contact = true;
                            break;

                        case boundary_conditions::preloadContact:
                            if (verbose) std::cout << "Setting preload contact bc " << std::endl;
                            BoundaryConditions.allow_preload = true;
                            BoundaryConditions.allow_contact = true;
                            break;

                        case boundary_conditions::fractureStressBC:                                  // case of setting up global fracture stress bc
                            if (verbose) std::cout << "Setting global fracture stress bc " << std::endl;
                            BoundaryConditions.allow_fracture = true;
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCStressModel = boundary_conditions::fractureStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).stress = &fractureStressBC::stress;
                            });

                            // remember the fracture stress bc id for debugging 
                            if (BoundaryConditions.fracture_bc_id >= 0) {
                                std::cout << "WARNING: multiple fracture BCs specified; "
                                             "overwriting previous fracture_bc_id="
                                          << BoundaryConditions.fracture_bc_id
                                          << " with bc_id=" << bc_id << std::endl;
                            }
                            BoundaryConditions.fracture_bc_id = static_cast<int>(bc_id);
                            break;
                      
                        default:
                            
                            std::cout << "ERROR: invalid stress boundary condition input: " << stress_model << std::endl;
                            throw std::runtime_error("**** stress BC model Not Understood ****");
                            break;
                        
                    } // end switch

                }
                else{
                    std::cout << "ERROR: invalid boundary condition option input in YAML file: " << stress_model << std::endl;
                    std::cout << "Valid options are: " << std::endl;

                    for (const auto& pair : map) {
                        std::cout << "\t" << pair.first << std::endl;
                    }


                    throw std::runtime_error("**** Boundary Condition Stress Model Not Understood ****");
                } // end if
            } // type of stress model

            else if (a_word.compare("qstatx_stress_model") == 0) {

                // Note: solver_id was retrieved at the top of the bc_id loop

                // find out how many stress bdy sets have been saved 
                size_t num_saved = BoundaryConditions.num_qstatx_stress_bdy_sets_in_solver.host(solver_id);
                BoundaryConditions.qstatx_stress_bdy_sets_in_solver.host(solver_id, num_saved) = bc_id;
                BoundaryConditions.num_qstatx_stress_bdy_sets_in_solver.host(solver_id) += 1;  // increment saved counter

                std::string qstatx_stress_model = bc_yaml[bc_id]["boundary_condition"][a_word].As<std::string>();

                auto map = bc_qstatx_stress_model_map; 

                // set the stress_model
                if (map.find(qstatx_stress_model) != map.end()) {
                    auto bc_qstatx_stress_model = map[qstatx_stress_model];

                    switch(map[qstatx_stress_model]){

                        case boundary_conditions::noQstatxStressBC :
                            std::cout << "Setting qstatx stress bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCQstatxStressModel = boundary_conditions::noQstatxStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).qstatx_stress = &NoQstatxStressBC::qstatx_stress;
                            });
                            break;

                        case boundary_conditions::uniformQstatxStressBC :
                            std::cout << "Setting qstatx stress bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCQstatxStressModel = boundary_conditions::uniformQstatxStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).qstatx_stress = &UniformQstatxStressBC::qstatx_stress;
                            });
                            break;

                        case boundary_conditions::linearQstatxStressBC:
                            std::cout << "Setting qstatx stress bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCQstatxStressModel = boundary_conditions::linearQstatxStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).qstatx_stress = &LinearQstatxStressBC::qstatx_stress;
                            });
                            break;

                        case boundary_conditions::cyclicQstatxStressBC:
                            std::cout << "Setting qstatx stress bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCQstatxStressModel = boundary_conditions::cyclicQstatxStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).qstatx_stress = &CyclicQstatxStressBC::qstatx_stress;
                            });
                            break;

                        case boundary_conditions::userDefinedQstatxStressBC:
                            std::cout << "Setting qstatx stress bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCQstatxStressModel = boundary_conditions::userDefinedQstatxStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).qstatx_stress = &UserDefinedQstatxStressBC::qstatx_stress;
                            });
                            break;

                        case boundary_conditions::uniformPressureQstatxStressBC:
                            std::cout << "Setting qstatx stress bc " << std::endl;

                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCQstatxStressModel = boundary_conditions::uniformPressureQstatxStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).qstatx_stress = &UniformPressureQstatxStressBC::qstatx_stress;
                            });
                            break;

                        case boundary_conditions::globalContactQstatxStressBC:
                            if (verbose) std::cout << "Setting contact bc " << std::endl;
                            BoundaryConditions.allow_contact = true;

                            // zero traction, so boundary_stress never calls a null pointer for this set
                            RUN({
                                BoundaryConditions.BoundaryConditionEnums(bc_id).BCQstatxStressModel = boundary_conditions::globalContactQstatxStressBC;
                                BoundaryConditions.BoundaryConditionFunctions(bc_id).qstatx_stress = &GlobalContactQstatxStressBC::qstatx_stress;
                            });
                            break;

                        default:

                            std::cout << "ERROR: invalid qstatx stress boundary condition input: " << qstatx_stress_model << std::endl;
                            throw std::runtime_error("**** qstatx stress BC model Not Understood ****");
                            break;

                    } // end switch

                }
                else{
                    std::cout << "ERROR: invalid boundary condition option input in YAML file: " << qstatx_stress_model << std::endl;
                    std::cout << "Valid options are: " << std::endl;

                    for (const auto& pair : map) {
                        std::cout << "\t" << pair.first << std::endl;
                    }


                    throw std::runtime_error("**** Boundary Condition Qstatx Stress Model Not Understood ****");
                } // end if
            } // type of qstatx stress model

            // get boundary condition location -- host or device
            else if (a_word.compare("location") == 0) {
                std::string location = bc_yaml[bc_id]["boundary_condition"][a_word].As<std::string>();

                auto map = bc_location_map;

                // set the location
                if (map.find(location) != map.end()) {
                    auto bc_location = map[location];
                    RUN({
                        BoundaryConditions.BoundaryConditionEnums(bc_id).Location = bc_location;
                    });

                }
                else{
                    std::cout << "ERROR: invalid boundary condition option input in YAML file: " << location << std::endl;
                    std::cout << "Valid options are: " << std::endl;

                    for (const auto& pair : map) {
                        std::cout << "\t" << pair.first << std::endl;
                    }
                    throw std::runtime_error("**** Boundary Conditions Not Understood ****");
                } // end if
            } // location

            // get boundary condition node geometry
            else if (a_word.compare("node") == 0) {

                // -----
                // loop over the sub fields under node
                // -----
                Yaml::Node& inps_subfields_yaml = bc_yaml[bc_id]["boundary_condition"]["node"];

                // store that this BC is going to tag nodes
                BoundaryConditions.is_node(bc_id) = true;

                // get the bc_geometery variables names set by the user
                std::vector<std::string> user_bc_node_inputs;
                
                // extract words from the input file and validate they are correct
                validate_inputs(inps_subfields_yaml, user_bc_node_inputs, str_bc_node_inps, bc_node_required_inps);


                // loop over the subfield words
                for(auto& a_subfield_word : user_bc_node_inputs){ 

                    if (a_subfield_word.compare("type") == 0){
                        std::string surface = bc_yaml[bc_id]["boundary_condition"]["node"][a_subfield_word].As<std::string>();

                        auto map = bc_surface_map;

                        // set the surface
                        if (map.find(surface) != map.end()) {
                            auto bc_surface = map[surface];
                            RUN({
                                BoundaryConditions.BoundaryConditionSetup(bc_id).surface = bc_surface;
                            });

                        }
                        else{
                            std::cout << "ERROR: invalid boundary condition option input in YAML file: " << surface << std::endl;
                            std::cout << "Valid options are: " << std::endl;

                            for (const auto& pair : map) {
                                std::cout << "\t" << pair.first << std::endl;
                            }
                            throw std::runtime_error("**** Boundary Condition Surface Inputs Not Understood ****");
                        } // end if

                    } // end if type
                    else if (a_subfield_word.compare("plane_position") == 0) {
                        real_t value = bc_yaml[bc_id]["boundary_condition"]["node"][a_subfield_word].As<double>();
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).value = value;
                        });
                    } // end if plane position
                    else if (a_subfield_word.compare("radius") == 0) {
                        real_t value = bc_yaml[bc_id]["boundary_condition"]["node"][a_subfield_word].As<double>();
                        if (value <= 0.0) {
                            Kokkos::abort("Exiting simulation. Radius must be greater than zero.");
                        }
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).value = value;
                        });
                    } // end if radius
                    else if (a_subfield_word.compare("tolerance") == 0) {
                        // the tolerance to tag a surface
                        real_t tolerance = bc_yaml[bc_id]["boundary_condition"]["node"][a_subfield_word].As<double>();
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).tolerance = tolerance;
                        });
                    } // end if tolerance 
                    else if (a_subfield_word.compare("origin") == 0) {
                        std::string origin = bc_yaml[bc_id]["boundary_condition"]["node"][a_subfield_word].As<std::string>();

                        // get the origin numbers, values are words
                        std::vector<std::string> numbers = exact_array_values(origin, ",");

                        real_t x1 = std::stod(numbers[0]);
                        real_t y1 = std::stod(numbers[1]);
                        real_t z1;

                        if(numbers.size()==3){ 
                            // 3D
                            z1 = std::stod(numbers[2]);
                        }
                        else {
                            // 2D
                            z1 = 0.0;
                        } //

                        // storing the origin values as (x1,y1,z1)

                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).origin[0] = x1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).origin[1] = y1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).origin[2] = z1;
                        });

                    } //end origin
                    else if (a_subfield_word.compare("direction") == 0) {
                        std::string direction = bc_yaml[bc_id]["boundary_condition"]["node"][a_subfield_word].As<std::string>();

                        // get the direction numbers, values are words
                        std::vector<std::string> numbers = exact_array_values(direction, ",");

                        real_t x1 = std::stod(numbers[0]);
                        real_t y1 = std::stod(numbers[1]);
                        real_t z1 = std::stod(numbers[2]);
                        // normalizing
                        real_t norm = Kokkos::sqrt(x1*x1 + y1*y1 + z1*z1);
                        if (norm == 0.0) {
                            Kokkos::abort("Please input non-zero direction.");
                        }
                        x1 = x1/norm;
                        y1 = y1/norm;
                        z1 = z1/norm;

                        // storing the direction values as (x1,y1,z1)
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).direction[0] = x1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).direction[1] = y1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).direction[2] = z1;
                        });

                    } // end direction
                    else if (a_subfield_word.compare("height") == 0) {
                        real_t value = bc_yaml[bc_id]["boundary_condition"]["node"][a_subfield_word].As<double>();
                        if (value <= 0.0) {
                            Kokkos::abort("Exiting simulation. Height must be greater than zero.");
                        }
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).height = value;
                        });
                    } // end if height
                    else if (a_subfield_word.compare("edge_lengths") == 0) {
                        std::string edge_lengths = bc_yaml[bc_id]["boundary_condition"]["node"][a_subfield_word].As<std::string>();

                        // get the edge_lengths numbers, values are words
                        std::vector<std::string> numbers = exact_array_values(edge_lengths, ",");

                        real_t x1 = std::stod(numbers[0]);
                        real_t y1 = std::stod(numbers[1]);
                        real_t z1;

                        if(numbers.size()==3){ 
                            // 3D
                            z1 = std::stod(numbers[2]);
                        }
                        else {
                            // 2D
                            z1 = 0.0;
                        } //

                        if (x1 <= 0.0 || y1 <= 0.0 || z1 <= 0.0) {
                            Kokkos::abort("Exiting simulation. Box is meant for 3D. Please set all 3 edge lengths.");
                        }

                        // storing the edge_lengths values as (x1,y1,z1)

                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).edge_lengths[0] = x1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).edge_lengths[1] = y1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).edge_lengths[2] = z1;
                        });

                    } // end edge_lengths
                    else {
                        // word is unknown
                        std::cout << "ERROR: invalid input under boundary condition geometery: " << a_subfield_word << std::endl;
                        std::cout << "Valid options are: " << std::endl;
                        for (const auto& element : str_bc_node_inps) {
                            std::cout << element << std::endl;
                        }
                        throw std::runtime_error("**** Boundary Conditions Not Understood ****");
                    }

                } // end loop over words in the subfield
            } // node

            // get boundary condition surface geometry
            else if (a_word.compare("surface") == 0) {

                // -----
                // loop over the sub fields under surface
                // -----
                Yaml::Node& inps_subfields_yaml = bc_yaml[bc_id]["boundary_condition"]["surface"];

                // get the bc_geometery variables names set by the user
                std::vector<std::string> user_bc_surface_inputs;
                
                // extract words from the input file and validate they are correct
                validate_inputs(inps_subfields_yaml, user_bc_surface_inputs, str_bc_surface_inps, bc_surface_required_inps);


                // loop over the subfield words
                for(auto& a_subfield_word : user_bc_surface_inputs){ 

                    if (a_subfield_word.compare("type") == 0){
                        std::string surface = bc_yaml[bc_id]["boundary_condition"]["surface"][a_subfield_word].As<std::string>();

                        auto map = bc_surface_map;

                        // set the surface
                        if (map.find(surface) != map.end()) {
                            auto bc_surface = map[surface];
                            RUN({
                                BoundaryConditions.BoundaryConditionSetup(bc_id).surface = bc_surface;
                            });

                        }
                        else{
                            std::cout << "ERROR: invalid boundary condition option input in YAML file: " << surface << std::endl;
                            std::cout << "Valid options are: " << std::endl;

                            for (const auto& pair : map) {
                                std::cout << "\t" << pair.first << std::endl;
                            }
                            throw std::runtime_error("**** Boundary Condition Surface Inputs Not Understood ****");
                        } // end if

                    } // end if type
                    else if (a_subfield_word.compare("plane_position") == 0) {
                        real_t value = bc_yaml[bc_id]["boundary_condition"]["surface"][a_subfield_word].As<double>();
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).value = value;
                        });
                    } // end if plane position
                    else if (a_subfield_word.compare("radius") == 0) {
                        real_t value = bc_yaml[bc_id]["boundary_condition"]["surface"][a_subfield_word].As<double>();
                        if (value <= 0.0) {
                            Kokkos::abort("Exiting simulation. Radius must be greater than zero.");
                        }
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).value = value;
                        });
                    } // end if radius
                    else if (a_subfield_word.compare("tolerance") == 0) {
                        // the tolerance to tag a surface
                        real_t tolerance = bc_yaml[bc_id]["boundary_condition"]["surface"][a_subfield_word].As<double>();
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).tolerance = tolerance;
                        });
                    } // end if tolerance 
                    else if (a_subfield_word.compare("origin") == 0) {
                        std::string origin = bc_yaml[bc_id]["boundary_condition"]["surface"][a_subfield_word].As<std::string>();

                        // get the origin numbers, values are words
                        std::vector<std::string> numbers = exact_array_values(origin, ",");

                        real_t x1 = std::stod(numbers[0]);
                        real_t y1 = std::stod(numbers[1]);
                        real_t z1;

                        if(numbers.size()==3){ 
                            // 3D
                            z1 = std::stod(numbers[2]);
                        }
                        else {
                            // 2D
                            z1 = 0.0;
                        } //

                        // storing the origin values as (x1,y1,z1)

                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).origin[0] = x1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).origin[1] = y1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).origin[2] = z1;
                        });

                    } //end origin
                    else if (a_subfield_word.compare("direction") == 0) {
                        std::string direction = bc_yaml[bc_id]["boundary_condition"]["surface"][a_subfield_word].As<std::string>();

                        // get the direction numbers, values are words
                        std::vector<std::string> numbers = exact_array_values(direction, ",");
                        
                        real_t x1 = std::stod(numbers[0]);
                        real_t y1 = std::stod(numbers[1]);
                        real_t z1 = std::stod(numbers[2]);
                        // normalizing
                        real_t norm = Kokkos::sqrt(x1*x1 + y1*y1 + z1*z1);
                        if (norm == 0.0) {
                            Kokkos::abort("Please input non-zero direction.");
                        }
                        x1 = x1/norm;
                        y1 = y1/norm;
                        z1 = z1/norm;

                        // storing the direction values as (x1,y1,z1)
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).direction[0] = x1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).direction[1] = y1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).direction[2] = z1;
                        });

                    } //end direction
                    else if (a_subfield_word.compare("height") == 0) {
                        real_t value = bc_yaml[bc_id]["boundary_condition"]["surface"][a_subfield_word].As<double>();
                        if (value <= 0.0) {
                            Kokkos::abort("Exiting simulation. Height must be greater than zero.");
                        }
                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).height = value;
                        });
                    } // end if height
                    else if (a_subfield_word.compare("edge_lengths") == 0) {
                        std::string edge_lengths = bc_yaml[bc_id]["boundary_condition"]["surface"][a_subfield_word].As<std::string>();

                        // get the edge_lengths numbers, values are words
                        std::vector<std::string> numbers = exact_array_values(edge_lengths, ",");

                        real_t x1 = std::stod(numbers[0]);
                        real_t y1 = std::stod(numbers[1]);
                        real_t z1;

                        if(numbers.size()==3){ 
                            // 3D
                            z1 = std::stod(numbers[2]);
                        }
                        else {
                            // 2D
                            z1 = 0.0;
                        } //

                        if (x1 <= 0.0 || y1 <= 0.0 || z1 <= 0.0) {
                            Kokkos::abort("Exiting simulation. Box is meant for 3D. Please set all 3 edge lengths.");
                        }

                        // storing the edge_lengths values as (x1,y1,z1)

                        RUN({
                            BoundaryConditions.BoundaryConditionSetup(bc_id).edge_lengths[0] = x1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).edge_lengths[1] = y1;
                            BoundaryConditions.BoundaryConditionSetup(bc_id).edge_lengths[2] = z1;
                        });

                    } // end edge_lengths
                    else {
                        // word is unknown
                        std::cout << "ERROR: invalid input under boundary condition geometery: " << a_subfield_word << std::endl;
                        std::cout << "Valid options are: " << std::endl;
                        for (const auto& element : str_bc_surface_inps) {
                            std::cout << element << std::endl;
                        }
                        throw std::runtime_error("**** Boundary Conditions Not Understood ****");
                    }

                } // end loop over words in the subfield
            } // surface

            
            // Set the global variables for velocity boundary condition models
            else if (a_word.compare("velocity_bc_global_vars") == 0) {
                Yaml::Node & vel_bc_global_vars_yaml = bc_yaml[bc_id]["boundary_condition"][a_word];

                size_t num_global_vars = vel_bc_global_vars_yaml.Size();

                if(num_global_vars > 100){
                    throw std::runtime_error("**** Per boundary condition, the code only supports up to 100 velocity global vars in the input file ****");
                } // end check on num_global_vars

                RUN({ 
                    BoundaryConditions.num_velocity_bc_global_vars(bc_id) = num_global_vars;
                });

                // store the global eos model parameters
                for (int global_var_id = 0; global_var_id < num_global_vars; global_var_id++) {
                    real_t velocity_bc_var = bc_yaml[bc_id]["boundary_condition"]["velocity_bc_global_vars"][global_var_id].As<double>();
                    
                    RUN({
                        tempVelocityBCGlobalVars(bc_id, global_var_id) = velocity_bc_var;
                    });

                } // end loop over global vars
            } // end else if on velocity_bc_global_vars

            // Set the global variables for displacement boundary condition models
            else if (a_word.compare("displacement_bc_global_vars") == 0) {
                Yaml::Node & disp_bc_global_vars_yaml = bc_yaml[bc_id]["boundary_condition"][a_word];

                size_t num_global_vars = disp_bc_global_vars_yaml.Size();

                if(num_global_vars > 100){
                    throw std::runtime_error("**** Per boundary condition, the code only supports up to 100 displacement global vars in the input file ****");
                } // end check on num_global_vars

                RUN({ 
                    BoundaryConditions.num_displacement_bc_global_vars(bc_id) = num_global_vars;
                });

                // store the global displacement parameters
                for (int global_var_id = 0; global_var_id < num_global_vars; global_var_id++) {
                    std::string var_str = bc_yaml[bc_id]["boundary_condition"]["displacement_bc_global_vars"][global_var_id].As<std::string>();

                    real_t displacement_bc_var = 0.0;

                    if (var_str == "x" || var_str == "X") {
                        displacement_bc_var = 0.0;
                    }
                    else if (var_str == "y" || var_str == "Y") {
                        displacement_bc_var = 1.0;
                    }
                    else if (var_str == "z" || var_str == "Z") {
                        displacement_bc_var = 2.0;
                    }
                    else {
                        // 2. If it's not x, y, or z, try to parse it as a number
                        try {
                            size_t idx;
                            displacement_bc_var = std::stod(var_str, &idx);

                            // Check for trailing garbage (e.g., "2E-5abc" or "10xyz")
                            if (idx < var_str.size()) {
                                throw std::invalid_argument("Trailing characters");
                            }
                        }
                        catch (const std::exception& e) {
                            // 3. Fall through to an error if std::stod fails or trailing characters exist
                            std::cerr << "ERROR: Invalid displacement boundary condition variable value '" << var_str << "' encountered.\n"
                                    << "Allowed values are 'x', 'y', 'z', or any valid number.\n";

                            // Crash/exit gracefully depending on your framework's error handling
                            throw std::runtime_error("Invalid YAML configuration value: " + var_str);
                        }
                    }

                    RUN({
                        tempDisplacementBCGlobalVars(bc_id, global_var_id) = displacement_bc_var;
                    });

                } // end loop over global vars
            } // end else if on displacement_bc_global_vars

            
            // Set the global variables for temperature boundary condition models
            else if (a_word.compare("temperature_bc_global_vars") == 0) {
                if (verbose) std::cout << "Inside temperature_bc_global_vars" << std::endl;
                Yaml::Node & temp_bc_global_vars_yaml = bc_yaml[bc_id]["boundary_condition"][a_word];

                size_t num_global_vars = temp_bc_global_vars_yaml.Size();

                if(num_global_vars > 100){
                    throw std::runtime_error("**** Per boundary condition, the code only supports up to 100 temperature global vars in the input file ****");
                } // end check on num_global_vars

                RUN({ 
                    BoundaryConditions.num_temperature_bc_global_vars(bc_id) = num_global_vars;
                });

                // Store the global temperature boundary condition variables
                for (int global_var_id = 0; global_var_id < num_global_vars; global_var_id++) {
                    real_t temperature_bc_var = bc_yaml[bc_id]["boundary_condition"]["temperature_bc_global_vars"][global_var_id].As<double>();
                    
                    RUN({
                        tempTemperatureBCGlobalVars(bc_id, global_var_id) = temperature_bc_var;
                    });

                }
            } // end else if on temperature_bc_global_vars

      
            // set the stress global values
            else if (a_word.compare("stress_bc_global_vars") == 0) {

                Yaml::Node & stress_bc_global_vars_yaml = bc_yaml[bc_id]["boundary_condition"][a_word];

                size_t num_global_vars = stress_bc_global_vars_yaml.Size();

                if(num_global_vars>100){
                    throw std::runtime_error("**** Per boundary condition, the code only supports up to 100 stress global vars in the input file ****");
                } // end check on num_global_vars

                RUN({ 
                    if (verbose) printf("num global stress vars = %zu \n", num_global_vars);
                    BoundaryConditions.num_stress_bc_global_vars(bc_id) = num_global_vars;
                });

                // store the global eos model parameters
                for (int global_var_id = 0; global_var_id < num_global_vars; global_var_id++) {
                    real_t stress_bc_var = bc_yaml[bc_id]["boundary_condition"]["stress_bc_global_vars"][global_var_id].As<double>();
                    

                    RUN({
                        tempStressBCGlobalVars(bc_id, global_var_id) = stress_bc_var;
                    });
                } // end loop over global vars
            } // end else if on stress_bc_global_vars

            // set the qstatx stress global values
            else if (a_word.compare("qstatx_stress_bc_global_vars") == 0) {

                Yaml::Node & qstatx_stress_bc_global_vars_yaml = bc_yaml[bc_id]["boundary_condition"][a_word];

                size_t num_global_vars = qstatx_stress_bc_global_vars_yaml.Size();

                if(num_global_vars>100){
                    throw std::runtime_error("**** Per boundary condition, the code only supports up to 100 qstatx stress global vars in the input file ****");
                } // end check on num_global_vars

                RUN({ 
                    printf("num global qstatx stress vars = %zu \n", num_global_vars);
                    BoundaryConditions.num_qstatx_stress_bc_global_vars(bc_id) = num_global_vars;
                });

                // store the qstatx stress parameters
                for (int global_var_id = 0; global_var_id < num_global_vars; global_var_id++) {
                    std::string var_str = bc_yaml[bc_id]["boundary_condition"]["qstatx_stress_bc_global_vars"][global_var_id].As<std::string>();

                    real_t qstatx_stress_bc_var = 0.0;

                    if (var_str == "x" || var_str == "X") {
                        qstatx_stress_bc_var = 0.0;
                    }
                    else if (var_str == "y" || var_str == "Y") {
                        qstatx_stress_bc_var = 1.0;
                    }
                    else if (var_str == "z" || var_str == "Z") {
                        qstatx_stress_bc_var = 2.0;
                    }
                    else {
                        // 2. If it's not x, y, or z, try to parse it as a number
                        try {
                            size_t idx;
                            qstatx_stress_bc_var = std::stod(var_str, &idx);

                            // Check for trailing garbage (e.g., "2E-5abc" or "10xyz")
                            if (idx < var_str.size()) {
                                throw std::invalid_argument("Trailing characters");
                            }
                        }
                        catch (const std::exception& e) {
                            // 3. Fall through to an error if std::stod fails or trailing characters exist
                            std::cerr << "ERROR: Invalid displacement boundary condition variable value '" << var_str << "' encountered.\n"
                                    << "Allowed values are 'x', 'y', 'z', or any valid number.\n";

                            // Crash/exit gracefully depending on your framework's error handling
                            throw std::runtime_error("Invalid YAML configuration value: " + var_str);
                        }
                    }

                    RUN({
                        tempQstatxStressBCGlobalVars(bc_id, global_var_id) = qstatx_stress_bc_var;
                    });

                } // end loop over global vars
            } // end else if on qstax_stress_bc_global_vars

            // set contact ieration variables
            else if (a_word.compare("contact_bc_vars") == 0) {
                
                Yaml::Node & contact_bc_vars_yaml = bc_yaml[bc_id]["boundary_condition"][a_word];

                size_t num_global_vars = contact_bc_vars_yaml.Size();

                if(num_global_vars != 2){
                    throw std::runtime_error("**** The code only supports 2 contact global vars in the input file ****");
                } // end check on num_global_vars

                BoundaryConditions.contact_max_local_iter = bc_yaml[bc_id]["boundary_condition"]["contact_bc_vars"][0].As<size_t>();
                BoundaryConditions.contact_max_global_iter = bc_yaml[bc_id]["boundary_condition"]["contact_bc_vars"][1].As<size_t>();
            } // end else if on contact_bc_global_vars
            else {
                std::cout << "ERROR: invalid input: " << a_word << std::endl;
                std::cout << "Valid options are: " << std::endl;
                for (const auto& element : str_bc_inps) {
                    std::cout << element << std::endl;
                }
                throw std::runtime_error("**** Boundary Conditions Not Understood ****");
            }
        } // end for words in boundary conditions


        // add checks for velocity vs time boundary condition


    } // end loop over BCs specified



     // allocate ragged right memory to hold the model global variables
    BoundaryConditions.velocity_bc_global_vars = RaggedRightArrayKokkos<real_t>(BoundaryConditions.num_velocity_bc_global_vars, "BoundaryConditions.velocity_bc_global_vars");

    BoundaryConditions.displacement_bc_global_vars = RaggedRightArrayKokkos<real_t>(BoundaryConditions.num_displacement_bc_global_vars, "BoundaryConditions.displacement_bc_global_vars");

    BoundaryConditions.temperature_bc_global_vars = RaggedRightArrayKokkos<real_t>(BoundaryConditions.num_temperature_bc_global_vars, "BoundaryConditions.temperature_bc_global_vars");

    BoundaryConditions.stress_bc_global_vars = RaggedRightArrayKokkos<real_t>(BoundaryConditions.num_stress_bc_global_vars, "BoundaryConditions.stress_bc_global_vars");

    BoundaryConditions.qstatx_stress_bc_global_vars = RaggedRightArrayKokkos<real_t>(BoundaryConditions.num_qstatx_stress_bc_global_vars, "BoundaryConditions.qstatx_stress_bc_global_vars");
   

    // ... allocate other bc global vars here

    // save the global variables
    FOR_ALL(bc_id, 0, num_bcs, {

        for (size_t var_lid = 0; var_lid < BoundaryConditions.num_velocity_bc_global_vars(bc_id); var_lid++){
            BoundaryConditions.velocity_bc_global_vars(bc_id, var_lid) = tempVelocityBCGlobalVars(bc_id, var_lid);
        } // end for eos var_lid

        for (size_t var_lid = 0; var_lid < BoundaryConditions.num_displacement_bc_global_vars(bc_id); var_lid++){
            BoundaryConditions.displacement_bc_global_vars(bc_id, var_lid) = tempDisplacementBCGlobalVars(bc_id, var_lid);
        } // end for eos var_lid

        for (size_t var_lid = 0; var_lid < BoundaryConditions.num_temperature_bc_global_vars(bc_id); var_lid++){
            BoundaryConditions.temperature_bc_global_vars(bc_id, var_lid) = tempTemperatureBCGlobalVars(bc_id, var_lid);
        } // end for var_lid
      
        for (size_t var_lid=0; var_lid<BoundaryConditions.num_stress_bc_global_vars(bc_id); var_lid++){
            BoundaryConditions.stress_bc_global_vars(bc_id, var_lid) = tempStressBCGlobalVars(bc_id, var_lid);
        } // end for eos var_lid

        for (size_t var_lid=0; var_lid<BoundaryConditions.num_qstatx_stress_bc_global_vars(bc_id); var_lid++){
            BoundaryConditions.qstatx_stress_bc_global_vars(bc_id, var_lid) = tempQstatxStressBCGlobalVars(bc_id, var_lid);
        } // end for eos var_lid


        // ... add other bc global vars here

    }); // end for loop over boundary conditions

    // copy the enum values to the host 
    BoundaryConditions.BoundaryConditionEnums.update_host();

} // end of function to parse bdy conditions
