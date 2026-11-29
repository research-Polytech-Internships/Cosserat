/******************************************************************************
*       SOFA, Simulation Open-Framework Architecture, development version     *
*                (c) 2006-2019 INRIA, USTL, UJF, CNRS, MGH                    *
*                                                                             *
* This program is free software; you can redistribute it and/or modify it     *
* under the terms of the GNU Lesser General Public License as published by    *
* the Free Software Foundation; either version 2.1 of the License, or (at     *
* your option) any later version.                                             *
*                                                                             *
* This program is distributed in the hope that it will be useful, but WITHOUT *
* ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
* FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
* for more details.                                                           *
*                                                                             *
* You should have received a copy of the GNU Lesser General Public License    *
* along with this program. If not, see <http://www.gnu.org/licenses/>.        *
*******************************************************************************
* Authors: The SOFA Team and external contributors (see Authors.txt)          *
*                                                                             *
* Contact information: contact@sofa-framework.org                             *
******************************************************************************/
#define SOFA_COSSERAT_CPP_LegendrePolynomialsMapping
#include <Cosserat/mapping/LegendrePolynomialsMapping.inl>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/core/ObjectFactory.h>

using namespace sofa::defaulttype;
namespace Cosserat::mapping
{
    template class SOFA_COSSERAT_API LegendrePolynomialsMapping< sofa::defaulttype::Vec3Types, sofa::defaulttype::Vec3Types >;
    template class SOFA_COSSERAT_API LegendrePolynomialsMapping< sofa::defaulttype::Vec6Types, sofa::defaulttype::Vec6Types >;
}

namespace Cosserat
{
    // Register in the Factory
    void registerLegendrePolynomialsMapping(sofa::core::ObjectFactory* factory) {
        factory->registerObjects(sofa::core::ObjectRegistrationData(
            "Strains given by a Legendre series: the input control points are the coefficients, each output point "
            "is the value of the series at one abscissa (used for the sections of Strain2FramesCosseratMapping, "
            "whose strain stays constant inside each section).")
                .add<mapping::LegendrePolynomialsMapping<Vec3Types, Vec3Types>>()
                .add<mapping::LegendrePolynomialsMapping<Vec6Types, Vec6Types>>());
    }

} // namespace cosserat
