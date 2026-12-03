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

/////////////////////////////////////////////////////////////////////////////////////
// ********** WARNING WARNING WARNING: TO BE REPLACED BY ELEMENTS ****************///
/////////////////////////////////////////////////////////////////////////////////////


#include "geometry_new.hpp"

/////////////////////////////////////////////////////////////////////////////
///
/// \fn get_bmatrix
///
/// \brief This function calculate the finite element B matrix:
///
///  B_p =  J^{-T} \cdot (\nabla_{xi} \phi_p w,   where:
///  \phi_p is the basis function for vertex p
///  w is the 1 gauss point for the cell (everything is evaluated at this point)
///  J^{-T} is the inverse transpose of the Jacobi matrix
///  \nabla_{xi} is the gradient operator in the reference coordinates
///  B_p is the OUTWARD corner area normal at node p
///
/// \param B matrix
/// \param Global index of the element
/// \param View of nodal position data
/// \param View of the elements node ids
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
void geometry::get_bmatrix(const ViewCArrayKokkos<real_t>& B_matrix,
    const size_t elem_gid,
    const MPICArrayKokkos<real_t>&    node_coords,
    const ViewCArrayKokkos<size_t>& elem_node_gids)
{
    const size_t num_nodes = 8;

    real_t x_array[8];
    real_t y_array[8];
    real_t z_array[8];

    // x, y, z coordinates of elem vertices
    auto x = ViewCArrayKokkos<real_t>(x_array, num_nodes);
    auto y = ViewCArrayKokkos<real_t>(y_array, num_nodes);
    auto z = ViewCArrayKokkos<real_t>(z_array, num_nodes);

    // get the coordinates of the nodes(rk,elem,node) in this element
    for (int node_lid = 0; node_lid < num_nodes; node_lid++) {
        x(node_lid) = node_coords(elem_node_gids(node_lid), 0);
        y(node_lid) = node_coords(elem_node_gids(node_lid), 1);
        z(node_lid) = node_coords(elem_node_gids(node_lid), 2);
    }     // end for


    real_t twelth = 1. / 12.;

    B_matrix(0, 0) = (+y(1) * (-z(3) - z(2) + z(4) + z(5) )
        + y(3) * (+z(1) - z(2) )
        + y(2) * (+z(1) + z(3) - z(4) - z(6) )
        + y(4) * (-z(1) + z(2) - z(5) + z(6) )
        + y(5) * (-z(1) + z(4) )
        + y(6) * (+z(2) - z(4) ) ) * twelth;

    B_matrix(1, 0) = (+y(0) * (+z(3) + z(2) - z(4) - z(5) )
        + y(3) * (-z(0) - z(2) + z(5) + z(7) )
        + y(2) * (-z(0) + z(3) )
        + y(4) * (+z(0) - z(5) )
        + y(5) * (+z(0) - z(3) + z(4) - z(7) )
        + y(7) * (-z(3) + z(5) ) ) * twelth;

    B_matrix(2, 0) = (+y(0) * (-z(1) - z(3) + z(4) + z(6) )
        + y(1) * (+z(0) - z(3) )
        + y(3) * (+z(0) + z(1) - z(7) - z(6) )
        + y(4) * (-z(0) + z(6) )
        + y(7) * (+z(3) - z(6) )
        + y(6) * (-z(0) + z(3) - z(4) + z(7) ) ) * twelth;

    B_matrix(3, 0) = (+y(0) * (-z(1) + z(2) )
        + y(1) * (+z(0) + z(2) - z(5) - z(7) )
        + y(2) * (-z(0) - z(1) + z(7) + z(6) )
        + y(5) * (+z(1) - z(7) )
        + y(7) * (+z(1) - z(2) + z(5) - z(6) )
        + y(6) * (-z(2) + z(7) ) ) * twelth;

    B_matrix(4, 0) = (+y(0) * (+z(1) - z(2) + z(5) - z(6) )
        + y(1) * (-z(0) + z(5) )
        + y(2) * (+z(0) - z(6) )
        + y(5) * (-z(0) - z(1) + z(7) + z(6) )
        + y(7) * (-z(5) + z(6) )
        + y(6) * (+z(0) + z(2) - z(5) - z(7) ) ) * twelth;

    B_matrix(5, 0) = (+y(0) * (+z(1) - z(4) )
        + y(1) * (-z(0) + z(3) - z(4) + z(7) )
        + y(3) * (-z(1) + z(7) )
        + y(4) * (+z(0) + z(1) - z(7) - z(6) )
        + y(7) * (-z(1) - z(3) + z(4) + z(6) )
        + y(6) * (+z(4) - z(7) ) ) * twelth;

    B_matrix(6, 0) = (+y(0) * (-z(2) + z(4) )
        + y(3) * (+z(2) - z(7) )
        + y(2) * (+z(0) - z(3) + z(4) - z(7) )
        + y(4) * (-z(0) - z(2) + z(5) + z(7) )
        + y(5) * (-z(4) + z(7) )
        + y(7) * (+z(3) + z(2) - z(4) - z(5) ) ) * twelth;

    B_matrix(7, 0) = (+y(1) * (+z(3) - z(5) )
        + y(3) * (-z(1) + z(2) - z(5) + z(6) )
        + y(2) * (-z(3) + z(6) )
        + y(4) * (+z(5) - z(6) )
        + y(5) * (+z(1) + z(3) - z(4) - z(6) )
        + y(6) * (-z(3) - z(2) + z(4) + z(5) ) ) * twelth;

    B_matrix(0, 1) = (+z(1) * (-x(3) - x(2) + x(4) + x(5) )
        + z(3) * (+x(1) - x(2) )
        + z(2) * (+x(1) + x(3) - x(4) - x(6) )
        + z(4) * (-x(1) + x(2) - x(5) + x(6) )
        + z(5) * (-x(1) + x(4) )
        + z(6) * (+x(2) - x(4) ) ) * twelth;

    B_matrix(1, 1) = (+z(0) * (+x(3) + x(2) - x(4) - x(5) )
        + z(3) * (-x(0) - x(2) + x(5) + x(7) )
        + z(2) * (-x(0) + x(3) )
        + z(4) * (+x(0) - x(5) )
        + z(5) * (+x(0) - x(3) + x(4) - x(7) )
        + z(7) * (-x(3) + x(5) ) ) * twelth;

    B_matrix(2, 1) = (+z(0) * (-x(1) - x(3) + x(4) + x(6) )
        + z(1) * (+x(0) - x(3) )
        + z(3) * (+x(0) + x(1) - x(7) - x(6) )
        + z(4) * (-x(0) + x(6) )
        + z(7) * (+x(3) - x(6) )
        + z(6) * (-x(0) + x(3) - x(4) + x(7) ) ) * twelth;

    B_matrix(3, 1) = (+z(0) * (-x(1) + x(2) )
        + z(1) * (+x(0) + x(2) - x(5) - x(7) )
        + z(2) * (-x(0) - x(1) + x(7) + x(6) )
        + z(5) * (+x(1) - x(7) )
        + z(7) * (+x(1) - x(2) + x(5) - x(6) )
        + z(6) * (-x(2) + x(7) ) ) * twelth;

    B_matrix(4, 1) = (+z(0) * (+x(1) - x(2) + x(5) - x(6) )
        + z(1) * (-x(0) + x(5) )
        + z(2) * (+x(0) - x(6) )
        + z(5) * (-x(0) - x(1) + x(7) + x(6) )
        + z(7) * (-x(5) + x(6) )
        + z(6) * (+x(0) + x(2) - x(5) - x(7) ) ) * twelth;

    B_matrix(5, 1) = (+z(0) * (+x(1) - x(4) )
        + z(1) * (-x(0) + x(3) - x(4) + x(7) )
        + z(3) * (-x(1) + x(7) )
        + z(4) * (+x(0) + x(1) - x(7) - x(6) )
        + z(7) * (-x(1) - x(3) + x(4) + x(6) )
        + z(6) * (+x(4) - x(7) ) ) * twelth;

    B_matrix(6, 1) = (+z(0) * (-x(2) + x(4) )
        + z(3) * (+x(2) - x(7) )
        + z(2) * (+x(0) - x(3) + x(4) - x(7) )
        + z(4) * (-x(0) - x(2) + x(5) + x(7) )
        + z(5) * (-x(4) + x(7) )
        + z(7) * (+x(3) + x(2) - x(4) - x(5) ) ) * twelth;

     B_matrix(7, 1) = (+z(1) * (+x(3) - x(5) )
        + z(3) * (-x(1) + x(2) - x(5) + x(6) )
        + z(2) * (-x(3) + x(6) )
        + z(4) * (+x(5) - x(6) )
        + z(5) * (+x(1) + x(3) - x(4) - x(6) )
        + z(6) * (-x(3) - x(2) + x(4) + x(5) ) ) * twelth;

    B_matrix(0, 2) = (+x(1) * (-y(3) - y(2) + y(4) + y(5) )
        + x(3) * (+y(1) - y(2) )
        + x(2) * (+y(1) + y(3) - y(4) - y(6) )
        + x(4) * (-y(1) + y(2) - y(5) + y(6) )
        + x(5) * (-y(1) + y(4) )
        + x(6) * (+y(2) - y(4) ) ) * twelth;

    B_matrix(1, 2) = (+x(0) * (+y(3) + y(2) - y(4) - y(5) )
        + x(3) * (-y(0) - y(2) + y(5) + y(7) )
        + x(2) * (-y(0) + y(3) )
        + x(4) * (+y(0) - y(5) )
        + x(5) * (+y(0) - y(3) + y(4) - y(7) )
        + x(7) * (-y(3) + y(5) ) ) * twelth;

    B_matrix(2, 2) = (+x(0) * (-y(1) - y(3) + y(4) + y(6) )
        + x(1) * (+y(0) - y(3) )
        + x(3) * (+y(0) + y(1) - y(7) - y(6) )
        + x(4) * (-y(0) + y(6) )
        + x(7) * (+y(3) - y(6) )
        + x(6) * (-y(0) + y(3) - y(4) + y(7) ) ) * twelth;

    B_matrix(3, 2) = (+x(0) * (-y(1) + y(2) )
        + x(1) * (+y(0) + y(2) - y(5) - y(7) )
        + x(2) * (-y(0) - y(1) + y(7) + y(6) )
        + x(5) * (+y(1) - y(7) )
        + x(7) * (+y(1) - y(2) + y(5) - y(6) )
        + x(6) * (-y(2) + y(7) ) ) * twelth;

    B_matrix(4, 2) = (+x(0) * (+y(1) - y(2) + y(5) - y(6) )
        + x(1) * (-y(0) + y(5) )
        + x(2) * (+y(0) - y(6) )
        + x(5) * (-y(0) - y(1) + y(7) + y(6) )
        + x(7) * (-y(5) + y(6) )
        + x(6) * (+y(0) + y(2) - y(5) - y(7) ) ) * twelth;

    B_matrix(5, 2) = (+x(0) * (+y(1) - y(4) )
        + x(1) * (-y(0) + y(3) - y(4) + y(7) )
        + x(3) * (-y(1) + y(7) )
        + x(4) * (+y(0) + y(1) - y(7) - y(6) )
        + x(7) * (-y(1) - y(3) + y(4) + y(6) )
        + x(6) * (+y(4) - y(7) ) ) * twelth;

    B_matrix(6, 2) = (+x(0) * (-y(2) + y(4) )
        + x(3) * (+y(2) - y(7) )
        + x(2) * (+y(0) - y(3) + y(4) - y(7) )
        + x(4) * (-y(0) - y(2) + y(5) + y(7) )
        + x(5) * (-y(4) + y(7) )
        + x(7) * (+y(3) + y(2) - y(4) - y(5) ) ) * twelth;

    B_matrix(7, 2) = (+x(1) * (+y(3) - y(5) )
        + x(3) * (-y(1) + y(2) - y(5) + y(6) )
        + x(2) * (-y(3) + y(6) )
        + x(4) * (+y(5) - y(6) )
        + x(5) * (+y(1) + y(3) - y(4) - y(6) )
        + x(6) * (-y(3) - y(2) + y(4) + y(5) ) ) * twelth;
} // end get_bmatrix

/////////////////////////////////////////////////////////////////////////////
///
/// \fn get_vol_quad
///
/// \brief True volume of a quad in RZ coords
///
/// \param Element volume
/// \param Global index of the element
/// \param Nodal coordinates
/// \param Global ids of the nodes in this element
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
void geometry::get_vol_quad(const DCArrayKokkos<real_t>& elem_vol,
    const size_t elem_gid,
    const MPICArrayKokkos<real_t>&    node_coords,
    const ViewCArrayKokkos<size_t>& elem_node_gids)
{
    elem_vol(elem_gid) = 0.0;

    const size_t num_nodes = 4;

    real_t x_array[4];
    real_t y_array[4];

    // x, y coordinates of elem vertices
    auto x = ViewCArrayKokkos<real_t>(x_array, num_nodes);
    auto y = ViewCArrayKokkos<real_t>(y_array, num_nodes);

    // get the coordinates of the nodes(rk,elem,node) in this element
    for (int node_lid = 0; node_lid < num_nodes; node_lid++) {
        x(node_lid) = node_coords(elem_node_gids(node_lid), 0);
        y(node_lid) = node_coords(elem_node_gids(node_lid), 1);
    }     // end for

    /* ensight node order   0 1 2 3
       Flanaghan node order 3 4 1 2
    */
    elem_vol(elem_gid) =
        ( (y(2) + y(3) + y(0)) * ((y(2) - y(3)) * (x(0) - x(3)) - (y(0) - y(3)) * (x(2) - x(3)) )
        + (y(0) + y(1) + y(2)) * ((y(0) - y(1)) * (x(2) - x(1)) - (y(2) - y(1)) * (x(0) - x(1))) ) / (real_t)6.0;
        
    elem_vol(elem_gid) = Kokkos::fmax(elem_vol(elem_gid), (real_t)1.0E-14);
    return;
} // end get_vol_quad

/////////////////////////////////////////////////////////////////////////////
///
/// \fn get_vol_hex
///
/// \brief Exact volume for a hex element
///
/// \param View of element volume data
/// \param Global element index
/// \param View into nodal position data
/// \param Runge Kutta time integration level
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
void geometry::get_vol_hex(const DCArrayKokkos<real_t>& elem_vol,
    const size_t elem_gid,
    const MPICArrayKokkos<real_t>&    node_coords,
    const ViewCArrayKokkos<size_t>& elem_node_gids)
{
    const size_t num_nodes = 8;

    real_t x_array[8];
    real_t y_array[8];
    real_t z_array[8];

    // x, y, z coordinates of elem vertices
    auto x = ViewCArrayKokkos<real_t>(x_array, num_nodes);
    auto y = ViewCArrayKokkos<real_t>(y_array, num_nodes);
    auto z = ViewCArrayKokkos<real_t>(z_array, num_nodes);

    // get the coordinates of the nodes(rk,elem,node) in this element
    for (int node_lid = 0; node_lid < num_nodes; node_lid++) {
        x(node_lid) = node_coords(elem_node_gids(node_lid), 0);
        y(node_lid) = node_coords(elem_node_gids(node_lid), 1);
        z(node_lid) = node_coords(elem_node_gids(node_lid), 2);
    }     // end for

    real_t twelth = 1. / 12.;

    // element volume
    elem_vol(elem_gid) =
        (x(1) * (y(2) * (-z(0) + z(3)) + y(4) * (z(0) - z(5)) + y(0) * (z(3) + z(2) - z(4) - z(5)) + y(7) * (-z(3) + z(5)) + y(5) * (z(0) - z(3) + z(4) - z(7)) + y(3) * (-z(0) - z(2) + z(5) + z(7))) +
        x(6) * (y(0) * (-z(2) + z(4)) + y(7) * (z(3) + z(2) - z(4) - z(5)) + y(3) * (z(2) - z(7)) + y(2) * (z(0) - z(3) + z(4) - z(7)) + y(5) * (-z(4) + z(7)) + y(4) * (-z(0) - z(2) + z(5) + z(7))) +
        x(2) * (y(1) * (z(0) - z(3)) + y(6) * (-z(0) + z(3) - z(4) + z(7)) + y(7) * (z(3) - z(6)) + y(3) * (z(0) + z(1) - z(7) - z(6)) + y(4) * (-z(0) + z(6)) + y(0) * (-z(1) - z(3) + z(4) + z(6))) +
        x(5) * (y(0) * (z(1) - z(4)) + y(6) * (z(4) - z(7)) + y(3) * (-z(1) + z(7)) + y(1) * (-z(0) + z(3) - z(4) + z(7)) + y(4) * (z(0) + z(1) - z(7) - z(6)) + y(7) * (-z(1) - z(3) + z(4) + z(6))) +
        x(7) * (y(1) * (z(3) - z(5)) + y(6) * (-z(3) - z(2) + z(4) + z(5)) + y(5) * (z(1) + z(3) - z(4) - z(6)) + y(4) * (z(5) - z(6)) + y(2) * (-z(3) + z(6)) + y(3) * (-z(1) + z(2) - z(5) + z(6))) +
        x(0) * (y(3) * (z(1) - z(2)) + y(6) * (z(2) - z(4)) + y(5) * (-z(1) + z(4)) + y(1) * (-z(3) - z(2) + z(4) + z(5)) + y(2) * (z(1) + z(3) - z(4) - z(6)) + y(4) * (-z(1) + z(2) - z(5) + z(6))) +
        x(3) * (y(0) * (-z(1) + z(2)) + y(5) * (z(1) - z(7)) + y(1) * (z(0) + z(2) - z(5) - z(7)) + y(6) * (-z(2) + z(7)) + y(7) * (z(1) - z(2) + z(5) - z(6)) + y(2) * (-z(0) - z(1) + z(7) + z(6))) +
        x(4) *
        (y(1) * (-z(0) + z(5)) + y(6) * (z(0) + z(2) - z(5) - z(7)) + y(2) * (z(0) - z(6)) + y(0) * (z(1) - z(2) + z(5) - z(6)) + y(7) * (-z(5) + z(6)) + y(5) * (-z(0) - z(1) + z(7) + z(6)))) *
        twelth;

    // std::cout<<"Calculating volume for hex = "<<elem_vol(elem_gid)<<std::endl;
    elem_vol(elem_gid) = Kokkos::fmax(elem_vol(elem_gid), (real_t)1.0E-14);

    return;
} // end get_vol_hex

/////////////////////////////////////////////////////////////////////////////
///
/// \fn get_vol
///
/// \brief Compute Volume of each finite element
///
/////////////////////////////////////////////////////////////////////////////
void geometry::get_vol(const DCArrayKokkos<real_t>& elem_vol,
    const MPICArrayKokkos<real_t>& node_coords,
    const swage::Mesh_t& mesh)
{
    const size_t num_dims = mesh.num_dims;

    if (num_dims == 2) {
        FOR_ALL(elem_gid, 0, mesh.num_elems, {
                // cut out the node_gids for this element
                ViewCArrayKokkos<size_t> elem_node_gids(&mesh.nodes_in_elem(elem_gid, 0), 4);
                get_vol_quad(elem_vol, elem_gid, node_coords, elem_node_gids);
            });
        Kokkos::fence();
    }
    else{
        FOR_ALL(elem_gid, 0, mesh.num_elems, {
                // cut out the node_gids for this element
                ViewCArrayKokkos<size_t> elem_node_gids(&mesh.nodes_in_elem(elem_gid, 0), 8);
                get_vol_hex(elem_vol, elem_gid, node_coords, elem_node_gids);
            });
        Kokkos::fence();
    }     // end if

    return;
} // end get_vol


/////////////////////////////////////////////////////////////////////////////
///
/// \fn get_bmatrix2D
///
/// \brief Calculate the 2D finite element B matrix
///
/// \param B Matrix
/// \param Global index of the element
/// \param Nodal coordinates
/// \param Global indices of the nodes of this element
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
void geometry::get_bmatrix2D(const ViewCArrayKokkos<real_t>& B_matrix,
    const size_t elem_gid,
    const MPICArrayKokkos<real_t>&    node_coords,
    const ViewCArrayKokkos<size_t>& elem_node_gids)
{
    const size_t num_nodes = 4;

    real_t x_array[4];
    real_t y_array[4];

    // x, y coordinates of elem vertices
    auto x = ViewCArrayKokkos<real_t>(x_array, num_nodes);
    auto y = ViewCArrayKokkos<real_t>(y_array, num_nodes);

    // get the coordinates of the nodes(rk,elem,node) in this element
    for (int node_lid = 0; node_lid < num_nodes; node_lid++) {
        x(node_lid) = node_coords(elem_node_gids(node_lid), 0);
        y(node_lid) = node_coords(elem_node_gids(node_lid), 1);
    }     // end for

    /* ensight node order   0 1 2 3
       Flanaghan node order 3 4 1 2
    */

    B_matrix(0, 0) = -(real_t)0.5 * (y(3) - y(1));
    B_matrix(1, 0) = -(real_t)0.5 * (y(0) - y(2));
    B_matrix(2, 0) = -(real_t)0.5 * (y(1) - y(3));
    B_matrix(3, 0) = -(real_t)0.5 * (y(2) - y(0));
    B_matrix(0, 1) = -(real_t)0.5 * (x(1) - x(3));
    B_matrix(1, 1) = -(real_t)0.5 * (x(2) - x(0));
    B_matrix(2, 1) = -(real_t)0.5 * (x(3) - x(1));
    B_matrix(3, 1) = -(real_t)0.5 * (x(0) - x(2));

    //
    /*
     The Flanagan and Belytschko paper has:
                      x                y
       node 1: 0.5*(y2 - y4)  ,  0.5*(x4 - x2)
       node 2: 0.5*(y3 - y1)  ,  0.5*(x1 - x3)
       node 3: 0.5*(y4 - y2)  ,  0.5*(x2 - x4)
       node 4: 0.5*(y1 - y3)  ,  0.5*(x3 - x1)

     Ensight order would be

       node 2: 0.5*(y3 - y1)  ,  0.5*(x1 - x3)
       node 3: 0.5*(y0 - y2)  ,  0.5*(x2 - x0)
       node 0: 0.5*(y1 - y3)  ,  0.5*(x3 - x1)
       node 1: 0.5*(y2 - y0)  ,  0.5*(x0 - x2)

     */

    return;
} // end get_bmatrix2D


/////////////////////////////////////////////////////////////////////////////
///
/// \fn get_area_quad
///
/// \brief Calculate the area of a elements face
///
/// \param Global index of the element
/// \param Nodal coordinates
/// \param Global ids of the nodes in this element
///
/// \return Elements face area (double)
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
double geometry::get_area_quad(const size_t   elem_gid,
    const MPICArrayKokkos<real_t>&    node_coords,
    const ViewCArrayKokkos<size_t>& elem_node_gids)
{
    real_t elem_area = 0.0;

    const size_t num_nodes = 4;

    real_t x_array[4];
    real_t y_array[4];

    // x, y coordinates of elem vertices
    auto x = ViewCArrayKokkos<real_t>(x_array, num_nodes);
    auto y = ViewCArrayKokkos<real_t>(y_array, num_nodes);

    // get the coordinates of the nodes(rk,elem,node) in this element
    for (int node_lid = 0; node_lid < num_nodes; node_lid++) {
        x(node_lid) = node_coords(elem_node_gids(node_lid), 0);
        y(node_lid) = node_coords(elem_node_gids(node_lid), 1);
    }     // end for

    /* ensight node order   0 1 2 3
       Flanaghan node order 3 4 1 2
    */

    // element facial area
    elem_area = (real_t)0.5 * ((x(0) - x(2)) * (y(1) - y(3)) + (x(3) - x(1)) * (y(0) - y(2)));

    return elem_area;
} // end get_area_quad

/////////////////////////////////////////////////////////////////////////////
///
/// \fn heron
///
/// \brief Calculate the area of a triangle using the heron algorithm
///
/// \param Node 1 X coordinate
/// \param Node 1 Y coordinate
/// \param Node 2 X coordinate
/// \param Node 2 Y coordinate
/// \param Node 3 X coordinate
/// \param Node 3 Y coordinate
///
/// \return Triangle area (double)
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
double geometry::heron(const real_t x1,
    const real_t y1,
    const real_t x2,
    const real_t y2,
    const real_t x3,
    const real_t y3)
{
    real_t S, a, b, c, area;

    S  = 0.0;
    a  = Kokkos::sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));
    S += a;
    b  = Kokkos::sqrt((x3 - x2) * (x3 - x2) + (y3 - y2) * (y3 - y2));
    S += b;
    c  = Kokkos::sqrt((x3 - x1) * (x3 - x1) + (y3 - y1) * (y3 - y1));
    S += c;

    S   *= (real_t)0.5;
    area = Kokkos::sqrt(S * (S - a) * (S - b) * (S - c));

    return area;
} // end heron


/////////////////////////////////////////////////////////////////////////////
///
/// \fn get_area_weights2D
///
/// \brief Calculate the corner weighted area
///
/// \param Corner areas
/// \param Element global index
/// \param Nodal coordinates
/// \param Node global IDs associated with this element
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
void geometry::get_area_weights2D(const ViewCArrayKokkos<real_t>& corner_areas,
    const size_t elem_gid,
    const MPICArrayKokkos<real_t>&    node_coords,
    const ViewCArrayKokkos<size_t>& elem_node_gids)
{
    const size_t num_nodes = 4;

    real_t x_array[4];
    real_t y_array[4];

    real_t rc, zc;
    real_t A12, A23, A34, A41;

    // x, y coordinates of elem vertices
    ViewCArrayKokkos<real_t> x(x_array, num_nodes);
    ViewCArrayKokkos<real_t> y(y_array, num_nodes);

    // get the coordinates of the nodes(rk,elem,node) in this element
    rc = zc = 0.0;
    for (int node_lid = 0; node_lid < num_nodes; node_lid++) {
        x(node_lid) = node_coords(elem_node_gids(node_lid), 0);
        y(node_lid) = node_coords(elem_node_gids(node_lid), 1);
        rc += (real_t)0.25 * y(node_lid);
        zc += (real_t)0.25 * x(node_lid);
    }     // end for

    /* ensight node order   0 1 2 3
       Barlow node order    1 2 3 4
    */

    A12 = heron(x(0), y(0), zc, rc, x(1), y(1));
    A23 = heron(x(1), y(1), zc, rc, x(2), y(2));
    A34 = heron(x(2), y(2), zc, rc, x(3), y(3));
    A41 = heron(x(3), y(3), zc, rc, x(0), y(0));

    corner_areas(0) = ((real_t)5. * A41 + (real_t)5. * A12 + A23 + A34) / (real_t)12.;
    corner_areas(1) = (A41 + (real_t)5. * A12 + (real_t)5. * A23 + A34) / (real_t)12.;
    corner_areas(2) = (A41 + A12 + (real_t)5. * A23 + (real_t)5. * A34) / (real_t)12.;
    corner_areas(3) = ((real_t)5. * A41 + A12 + A23 + (real_t)5. * A34) / (real_t)12.;

    return;
} // end get_area_weights2D


/////////////////////////////////////////////////////////////////////////////
///
/// \fn check_bdy_surf
///
/// \brief routine for checking to see if a surface is on a boundary
///
/// \param Global id of a surface
/// \param Boundary condition tag (bc_tag = 0 xplane, 1 yplane, 2 zplane, 3 cylinder, 4 is shell)
/// \param Plane value
/// \param Simulation mesh
/// \param Nodal coordinates
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
size_t check_bdy_surf(const size_t surf_gid,
    const int     this_bc_tag,
    const real_t  val,
    const real_t  tolerance,
    const real_t  orig_x,
    const real_t  orig_y,
    const real_t  orig_z,
    real_t  height,
    const real_t  dx,
    const real_t  dy,
    const real_t  dz,
    const real_t  dir_x,
    const real_t  dir_y,
    const real_t  dir_z,
    const swage::Mesh_t& mesh,
    const MPICArrayKokkos<real_t>& node_coords)
{
    size_t num_dims = mesh.num_dims;

    // default bool is not on the boundary
    size_t is_on_bdy = 0;

    // the surface node coordinates
    real_t these_surf_coords[3];  // Note: cannot allocated array with num_dims

    // loop over the nodes on the surface
    for (size_t surf_node_lid = 0; surf_node_lid < mesh.num_nodes_in_surf; surf_node_lid++) {
        // get the nodal_gid for this node in the surface
        size_t node_gid = mesh.nodes_in_surf(surf_gid, surf_node_lid);

        for (size_t dim = 0; dim < num_dims; dim++) {
            these_surf_coords[dim] = node_coords(node_gid, dim); 
        } // end for dim

        // a x-plane
        if (this_bc_tag == 0) {
            if (Kokkos::fabs(these_surf_coords[0] - val) <= tolerance) {
                is_on_bdy += 1;
            }
        } // end if on type
        // a y-plane
        else if (this_bc_tag == 1) {
            if (Kokkos::fabs(these_surf_coords[1] - val) <= tolerance) {
                is_on_bdy += 1;
            }
        } // end if on type
        // a z-plane
        else if (this_bc_tag == 2) {
            if (Kokkos::fabs(these_surf_coords[2] - val) <= tolerance) {
                is_on_bdy += 1;
            }
        } // end if on type
        // cylindrical shell
        else if (this_bc_tag == 3) {
            if (num_dims == 2) {
                height = 1.0;
            }
            // origin is the center of the cylinder
            // get vector from node to origin
            const real_t vx = these_surf_coords[0] - orig_x;
            const real_t vy = these_surf_coords[1] - orig_y;
            const real_t vz = these_surf_coords[2] - orig_z;
            // dot product with direction vector to get signed distance along orientation direction
            real_t signed_dist;
            if (num_dims == 3) {
                signed_dist = vx*dir_x + vy*dir_y + vz*dir_z;
            } else {
                signed_dist = vx*dir_x + vy*dir_y;
            }
            // get distance from the axis
            real_t rho;
            if (num_dims == 3) {
                rho = Kokkos::sqrt(Kokkos::fmax(((vx*vx + vy*vy + vz*vz) - signed_dist*signed_dist), (real_t)0.0));
            } else {
                rho = Kokkos::sqrt(Kokkos::fmax(((vx*vx + vy*vy) - signed_dist*signed_dist), (real_t)0.0));
            }

            // inside the cylinder if:
            // distance along orientation direction is less than half the height
            // inside the radius of the cylinder
            if (Kokkos::fabs(signed_dist) <= 0.5*height + tolerance && Kokkos::fabs(rho - val) <= tolerance) {
                is_on_bdy += 1;
            }

        } // end if on type
        // spherical volume where radius = sqrt(dx^2 + dy^2 + dz^2)
        else if (this_bc_tag == 4) {
            real_t R = Kokkos::sqrt((these_surf_coords[0] - orig_x) * (these_surf_coords[0] - orig_x) +
                            (these_surf_coords[1] - orig_y) * (these_surf_coords[1] - orig_y) +
                            (these_surf_coords[2] - orig_z) * (these_surf_coords[2] - orig_z));

            if (R <= val + tolerance) {
                is_on_bdy += 1;
            }
        } // end if on type
        // conical volume
        else if (this_bc_tag == 6) {
            // origin is the tip of the cone
            // radius is the radius at the height of the cone
            // direction is from tip towards base of cone

            // get vector from node to origin
            const real_t vx = these_surf_coords[0] - orig_x;
            const real_t vy = these_surf_coords[1] - orig_y;
            const real_t vz = these_surf_coords[2] - orig_z;
            // dot product with direction vector to get signed distance along orientation direction
            const real_t signed_dist = vx*dir_x + vy*dir_y + vz*dir_z;
            // get distance from the axis
            const real_t rho = Kokkos::sqrt(Kokkos::fmax(((vx*vx + vy*vy + vz*vz) - signed_dist*signed_dist), (real_t)0.0));

            // inside the cone if:
            // 0 <= signed_dist <= height: since origin is at the tip the point of interest must be within the entire height of the cone
            // inside the radius of the cone accounting for the linear variation of radius
            if (signed_dist >= 0.0 - tolerance && signed_dist <= height + tolerance && rho <= (val / height) * signed_dist + tolerance) {
                is_on_bdy += 1;
            }

        } // end if on type
        // hexahedral volume
        else if (this_bc_tag == 7) {

            // origin is the center of the box
            if (Kokkos::fabs(these_surf_coords[0] - orig_x) <= 0.5*dx + tolerance && Kokkos::fabs(these_surf_coords[1] - orig_y) <= 0.5*dy + tolerance && Kokkos::fabs(these_surf_coords[2] - orig_z) <= 0.5*dz + tolerance) {
                is_on_bdy += 1;
            }

        } // end if on type
    } // end for nodes in the surface

    // if all nodes in the surface are on the geometry
    if (is_on_bdy == mesh.num_nodes_in_surf) {
        is_on_bdy = 1;
    }
    else{
        is_on_bdy = 0;
    }

    return is_on_bdy;
} // end method to check bdy

/////////////////////////////////////////////////////////////////////////////
///
/// \fn check_bdy_node
///
/// \brief routine for checking to see if a node is on a boundary
///
/// \param Global id of a node
/// \param Boundary condition tag (bc_tag = 0 xplane, 1 yplane, 2 zplane, 3 cylinder, 4 is shell)
/// \param Plane value
/// \param Simulation mesh
/// \param Nodal coordinates
///
/////////////////////////////////////////////////////////////////////////////
KOKKOS_FUNCTION
size_t check_bdy_node(const size_t node_gid,
    const int     this_bc_tag,
    const real_t  val,
    const real_t  tolerance,
    const real_t  orig_x,
    const real_t  orig_y,
    const real_t  orig_z,
    real_t  height,
    const real_t  dx,
    const real_t  dy,
    const real_t  dz,
    const real_t  dir_x,
    const real_t  dir_y,
    const real_t  dir_z,
    const swage::Mesh_t& mesh,
    const MPICArrayKokkos<real_t>& node_coords)
{
    size_t num_dims = mesh.num_dims;

    // default bool is not on the boundary
    size_t is_on_bdy = 0;

    // the node coordinates
    real_t these_node_coords[3];  // Note: cannot allocated array with num_dims

    for (size_t dim = 0; dim < num_dims; dim++) {
        these_node_coords[dim] = node_coords(node_gid, dim); 
    } // end for dim

    // a x-plane
    if (this_bc_tag == 0) {
        if (Kokkos::fabs(these_node_coords[0] - val) <= tolerance) {
            is_on_bdy = 1;
        }
    } // end if on type
    // a y-plane
    else if (this_bc_tag == 1) {
        if (Kokkos::fabs(these_node_coords[1] - val) <= tolerance) {
            is_on_bdy = 1;
        }
    } // end if on type
    // a z-plane
    else if (this_bc_tag == 2) {
        if (Kokkos::fabs(these_node_coords[2] - val) <= tolerance) {
            is_on_bdy = 1;
        }
    } // end if on type
    // cylindrical shell
    else if (this_bc_tag == 3) {
        if (num_dims == 2) {
            height = 1.0;
        }
        // origin is the center of the cylinder
        // get vector from node to origin
        const real_t vx = these_node_coords[0] - orig_x;
        const real_t vy = these_node_coords[1] - orig_y;
        const real_t vz = these_node_coords[2] - orig_z;
        // dot product with direction vector to get signed distance along orientation direction
        real_t signed_dist;
        if (num_dims == 3) {
            signed_dist = vx*dir_x + vy*dir_y + vz*dir_z;
        } else {
            signed_dist = vx*dir_x + vy*dir_y;
        }
        // get distance from the axis
        real_t rho;
        if (num_dims == 3) {
            rho = Kokkos::sqrt(Kokkos::fmax(((vx*vx + vy*vy + vz*vz) - signed_dist*signed_dist), (real_t)0.0));
        } else {
            rho = Kokkos::sqrt(Kokkos::fmax(((vx*vx + vy*vy) - signed_dist*signed_dist), (real_t)0.0));
        }

        // inside the cylinder if:
        // distance along orientation direction is less than half the height
        // inside the radius of the cylinder
        if (Kokkos::fabs(signed_dist) <= 0.5*height + tolerance && Kokkos::fabs(rho - val) <= tolerance) {
            is_on_bdy += 1;
        }

    } // end if on type
    // spherical volume where radius = sqrt(dx^2 + dy^2 + dz^2)
    else if (this_bc_tag == 4) {
        real_t R = Kokkos::sqrt((these_node_coords[0] - orig_x) * (these_node_coords[0] - orig_x) +
                        (these_node_coords[1] - orig_y) * (these_node_coords[1] - orig_y) +
                        (these_node_coords[2] - orig_z) * (these_node_coords[2] - orig_z));

        if (R <= val + tolerance) {
            is_on_bdy = 1;
        }
    } // end if on type
    // conical volume
    else if (this_bc_tag == 6) {
        // origin is the tip of the cone
        // radius is the radius at the height of the cone
        // direction is from tip towards base of cone

        // get vector from node to origin
        const real_t vx = these_node_coords[0] - orig_x;
        const real_t vy = these_node_coords[1] - orig_y;
        const real_t vz = these_node_coords[2] - orig_z;
        // dot product with direction vector to get signed distance along orientation direction
        const real_t signed_dist = vx*dir_x + vy*dir_y + vz*dir_z;
        // get distance from the axis
        const real_t rho = Kokkos::sqrt(Kokkos::fmax(((vx*vx + vy*vy + vz*vz) - signed_dist*signed_dist), (real_t)0.0));

        // inside the cone if:
        // 0 <= signed_dist <= height: since origin is at the tip the point of interest must be within the entire height of the cone
        // inside the radius of the cone accounting for the linear variation of radius
        if (signed_dist >= 0.0 - tolerance && signed_dist <= height + tolerance && rho <= (val / height) * signed_dist + tolerance) {
            is_on_bdy += 1;
        }

    } // end if on type
    // hexahedral volume
    else if (this_bc_tag == 7) {

        // origin is the center of the box
        if (Kokkos::fabs(these_node_coords[0] - orig_x) <= 0.5*dx + tolerance && Kokkos::fabs(these_node_coords[1] - orig_y) <= 0.5*dy + tolerance && Kokkos::fabs(these_node_coords[2] - orig_z) <= 0.5*dz + tolerance) {
            is_on_bdy += 1;
        }

    } // end if on type

    return is_on_bdy;
} // end method to check bdy


/////////////////////////////////////////////////////////////////////////////
///
/// \fn tag_bdys
///
/// \brief set planes for tagging sub sets of boundary surfaces and nodes
///
/// \param Boundary condition
/// \param Simulation mesh
/// \param Nodal coordinates
///
/////////////////////////////////////////////////////////////////////////////
void tag_bdys(const BoundaryCondition_t& boundary,
    swage::Mesh_t& mesh,
    const MPICArrayKokkos<real_t>& node_coords)
{
    // create a temporary storage for the bdy surfaces in a set
    DynamicRaggedRightArrayKokkos<size_t> temp_bdy_surfs_in_set (mesh.num_bdy_sets, mesh.num_bdy_surfs, "temp_bdy_surfs_in_set");

    // create a temporary storage for the bdy nodes in a set
    DynamicRaggedRightArrayKokkos<size_t> temp_bdy_nodes_in_set (mesh.num_bdy_sets, mesh.num_bdy_nodes, "temp_bdy_nodes_in_set");

    // in tag_bdys, right after constructing the temporaries
    FOR_ALL(bdy_set, 0, mesh.num_bdy_sets, {
        temp_bdy_surfs_in_set.stride(bdy_set) = 0;
        temp_bdy_nodes_in_set.stride(bdy_set) = 0;
    });
    Kokkos::fence();

    // size and initialize the number of bdy surfaces in a set to zero
    mesh.num_bdy_surfs_in_set = DCArrayKokkos<size_t> (mesh.num_bdy_sets, "mesh.num_bdy_surfs_in_set");
    mesh.num_bdy_surfs_in_set.set_values(0); // array length is num_bdy_sets

    // If no boundaries, still build the (empty) boundary node sets so
    // mesh.num_bdy_nodes_in_set and mesh.bdy_nodes_in_set are allocated, then return
    if(mesh.num_bdy_sets == 0) {
        build_boundry_node_sets(mesh, temp_bdy_nodes_in_set, boundary.is_node);
        return;
    }


    for (int bdy_set = 0; bdy_set < mesh.num_bdy_sets; bdy_set++) {
        // tag boundaries
        if (!boundary.is_node(bdy_set)) { // if surface tagging
            // save the boundary surfaces to this set that are on the plane, spheres, etc.
            FOR_ALL(bdy_surf_lid, 0, mesh.num_bdy_surfs, {
                const int bc_tag_id = boundary.BoundaryConditionSetup(bdy_set).surface;
                const real_t value  = boundary.BoundaryConditionSetup(bdy_set).value;
                const real_t tolerance = boundary.BoundaryConditionSetup(bdy_set).tolerance;
                const real_t orig_x = boundary.BoundaryConditionSetup(bdy_set).origin[0];
                const real_t orig_y = boundary.BoundaryConditionSetup(bdy_set).origin[1];
                const real_t orig_z = boundary.BoundaryConditionSetup(bdy_set).origin[2];
                real_t height = boundary.BoundaryConditionSetup(bdy_set).height;
                const real_t dx = boundary.BoundaryConditionSetup(bdy_set).edge_lengths[0];
                const real_t dy = boundary.BoundaryConditionSetup(bdy_set).edge_lengths[1];
                const real_t dz = boundary.BoundaryConditionSetup(bdy_set).edge_lengths[2];
                const real_t dir_x = boundary.BoundaryConditionSetup(bdy_set).direction[0];
                const real_t dir_y = boundary.BoundaryConditionSetup(bdy_set).direction[1];
                const real_t dir_z = boundary.BoundaryConditionSetup(bdy_set).direction[2];

                // save the surface index
                size_t bdy_surf_gid = mesh.bdy_surfs(bdy_surf_lid);

                // check to see if this surface is on the specified plane
                size_t is_on_bdy = check_bdy_surf(bdy_surf_gid,
                                                  bc_tag_id,
                                                  value,
                                                  tolerance,
                                                  orig_x,
                                                  orig_y,
                                                  orig_z,
                                                  height,
                                                  dx,
                                                  dy,
                                                  dz,
                                                  dir_x,
                                                  dir_y,
                                                  dir_z,
                                                  mesh,
                                                  node_coords); // no=0, yes=1

                if (is_on_bdy == 1) {
                    // atomically claim a unique slot and increment the stride
                    const size_t index = Kokkos::atomic_fetch_add(&temp_bdy_surfs_in_set.stride(bdy_set), static_cast<size_t>(1));

                    Kokkos::atomic_add(&mesh.num_bdy_surfs_in_set(bdy_set), static_cast<size_t>(1));

                    // save the bdy_surf_gid
                    temp_bdy_surfs_in_set(bdy_set, index) = bdy_surf_gid;
                } // end if
            });
            Kokkos::fence();
        } // end if
        else { // else node tagging
            // save the boundary nodes to this set that are on the plane, spheres, etc.
            FOR_ALL(bdy_node_lid, 0, mesh.num_bdy_nodes, {
                const int bc_tag_id = boundary.BoundaryConditionSetup(bdy_set).surface;
                const real_t value  = boundary.BoundaryConditionSetup(bdy_set).value;
                const real_t tolerance = boundary.BoundaryConditionSetup(bdy_set).tolerance;
                const real_t orig_x = boundary.BoundaryConditionSetup(bdy_set).origin[0];
                const real_t orig_y = boundary.BoundaryConditionSetup(bdy_set).origin[1];
                const real_t orig_z = boundary.BoundaryConditionSetup(bdy_set).origin[2];
                real_t height = boundary.BoundaryConditionSetup(bdy_set).height;
                const real_t dx = boundary.BoundaryConditionSetup(bdy_set).edge_lengths[0];
                const real_t dy = boundary.BoundaryConditionSetup(bdy_set).edge_lengths[1];
                const real_t dz = boundary.BoundaryConditionSetup(bdy_set).edge_lengths[2];
                const real_t dir_x = boundary.BoundaryConditionSetup(bdy_set).direction[0];
                const real_t dir_y = boundary.BoundaryConditionSetup(bdy_set).direction[1];
                const real_t dir_z = boundary.BoundaryConditionSetup(bdy_set).direction[2];
                
                // save the node index
                size_t bdy_node_gid = mesh.bdy_nodes(bdy_node_lid);

                // check to see if this node is on the specified plane
                size_t is_on_bdy = check_bdy_node(bdy_node_gid,
                                                  bc_tag_id,
                                                  value,
                                                  tolerance,
                                                  orig_x,
                                                  orig_y,
                                                  orig_z,
                                                  height,
                                                  dx,
                                                  dy,
                                                  dz,
                                                  dir_x,
                                                  dir_y,
                                                  dir_z,
                                                  mesh,
                                                  node_coords); // no=0, yes=1

                if (is_on_bdy == 1) {
                    // atomically claim a unique slot and increment the stride
                    const size_t index = Kokkos::atomic_fetch_add(&temp_bdy_nodes_in_set.stride(bdy_set), static_cast<size_t>(1));

                    // save the bdy_node_gid
                    temp_bdy_nodes_in_set(bdy_set, index) = bdy_node_gid;
                } // end if
            });
            Kokkos::fence();
        } // end else
    } // end for over boundary sets
    mesh.num_bdy_surfs_in_set.update_host(); // save to host


    // allocate RaggedRightArray
    mesh.bdy_surfs_in_set = RaggedRightArrayKokkos<size_t>(mesh.num_bdy_surfs_in_set, "mesh.bdy_surfs_in_set");


    // save the bdy_surf_gid in temp_bdy_surfs_in_set to bdy_surfs_in_set
    for(size_t bdy_set = 0; bdy_set<mesh.num_bdy_sets; bdy_set++){

        if (!boundary.is_node(bdy_set)) {
            FOR_ALL(bdy_surf_lid, 0, mesh.num_bdy_surfs_in_set.host(bdy_set), {

                // save the bdy_surf_gid to RaggedRightArray
                mesh.bdy_surfs_in_set(bdy_set, bdy_surf_lid) = temp_bdy_surfs_in_set(bdy_set, bdy_surf_lid);

            }); // end FOR_ALL over all surfaces
        }

    } // end for bdy_set
    Kokkos::fence();

    // build the boundary node sets
    build_boundry_node_sets(mesh, temp_bdy_nodes_in_set, boundary.is_node);

    return;
} // end tag



/////////////////////////////////////////////////////////////////////////////
///
/// \fn build_boundry_node_sets
///
/// \brief Build sets of boundary nodes
///
/////////////////////////////////////////////////////////////////////////////
void build_boundry_node_sets(swage::Mesh_t& mesh, DynamicRaggedRightArrayKokkos<size_t>& temp_bdy_nodes_in_set, const CArray<bool>& is_node)
{
    const size_t num_bdy_sets       = mesh.num_bdy_sets;
    const size_t num_nodes_in_surf  = mesh.num_nodes_in_surf;

    mesh.num_bdy_nodes_in_set = DCArrayKokkos<size_t>(num_bdy_sets, "mesh.num_bdy_nodes_in_set");
    mesh.num_bdy_nodes_in_set.set_values(0);

    // Shallow (view) copies so the lambdas don't capture the entire mesh struct
    auto num_bdy_nodes_in_set = mesh.num_bdy_nodes_in_set;
    auto bdy_surfs_in_set     = mesh.bdy_surfs_in_set;
    auto nodes_in_surf        = mesh.nodes_in_surf;

    // last boundary set that claimed each node (-1 = never claimed)
    CArrayKokkos<long long int> node_last_set(mesh.num_nodes, "node_last_set");
    node_last_set.set_values(-1);

    // find the unique nodes in each set
    for (size_t bdy_set = 0; bdy_set < num_bdy_sets; bdy_set++) {
        if (!is_node(bdy_set)) {
            // loop bound is evaluated on the host
            const size_t num_surfs_in_set = mesh.num_bdy_surfs_in_set.host(bdy_set);

            FOR_ALL(bdy_surf_lid, 0, num_surfs_in_set,
                    node_lid,     0, num_nodes_in_surf, {

                const size_t surf_gid = bdy_surfs_in_set(bdy_set, bdy_surf_lid);
                const size_t node_gid = nodes_in_surf(surf_gid, node_lid);

                // only one thread per (set, node) sees a value != bdy_set
                const long long int old =
                    Kokkos::atomic_exchange(&node_last_set(node_gid), (long long int)bdy_set);

                if (old != (long long int)bdy_set) {
                    // reserve a unique slot; stride is incremented before the write,
                    // matching the original stride++ then write ordering
                    const size_t slot =
                        Kokkos::atomic_fetch_add(&temp_bdy_nodes_in_set.stride(bdy_set), size_t(1));

                    temp_bdy_nodes_in_set(bdy_set, slot) = node_gid;
                }
            });
        }
    } // end for bdy_set

    // the counts are just the final strides
    FOR_ALL(bdy_set, 0, num_bdy_sets, {
        num_bdy_nodes_in_set(bdy_set) = temp_bdy_nodes_in_set.stride(bdy_set);
    });
    Kokkos::fence();

    // make sure the host has the counts before building the ragged array
    mesh.num_bdy_nodes_in_set.update_host();

    // allocate the RaggedRight bdy_nodes_in_set array
    mesh.bdy_nodes_in_set = RaggedRightArrayKokkos<size_t>(mesh.num_bdy_nodes_in_set, "mesh.bdy_nodes_in_set");
    auto bdy_nodes_in_set = mesh.bdy_nodes_in_set;

    FOR_ALL(bdy_set, 0, num_bdy_sets, {
        for (size_t bdy_node_lid = 0; bdy_node_lid < num_bdy_nodes_in_set(bdy_set); bdy_node_lid++) {
            bdy_nodes_in_set(bdy_set, bdy_node_lid) = temp_bdy_nodes_in_set(bdy_set, bdy_node_lid);
        }
    });
    Kokkos::fence();
}
