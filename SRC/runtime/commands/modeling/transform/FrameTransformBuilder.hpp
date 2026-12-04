//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Written: Claudio M. Perez
//
#pragma once
#include <map>
#include <TaggedObject.h>
#include <VectorND.h>
#include <Vector3D.h>
#include <Rotations.h>

#include <FrameTransform.h>
#include <LinearFrameTransf.h>
#include <SouzaFrameTransf.h>
#include <PDeltaFrameTransf3d.h>
#include <EuclidFrameTransf.h>
#include <Isometry/RankinIsometry.h>
#include <Isometry/CrisfieldIsometry.h>
#include <Isometry/BattiniIsometry.h>
#include <Isometry/LinearIsometry.h>
#include <Isometry/SphericalIsometry.h>
#include <Isometry/IdentityIsometry.h>
#if 0
#include <Isometry/LinearRankin.h>
#include <Isometry/Crisfield06.h>
#endif 

namespace OpenSees {

class FrameTransformBuilder : public TaggedObject {
public:
    enum class TransformType {
      Unknown,
      Linear_O3,
      LinearIsometric_X1,

      Corotational_O3,
      // Corotational_X1,
      Corotational02_X1,
      Corotational03_X1,
      Corotational04_X1,
      Corotational05_X1,
      Corotational06_X1,

      Spherical_X1,
      Identity_X1,

      PDelta_O3,
      PDelta_X1,
    };

    FrameTransformBuilder(int ndm, int tag, TransformType type, const char *n) 
    : ndm(ndm), 
      TaggedObject(tag), 
      vz{{0, 0, 0}}, 
      offsets{},
      offset_flags(0),
      type(type)
    {
      snprintf(name, sizeof(name), "%s", n);
    }

    virtual ~FrameTransformBuilder() {}

    template<int nn, int ndf>
    FrameTransform<nn, ndf> *
    create(int flags = 0,
           Rotations::Parameters rotation_type = Rotations::Parameters::None
    )
    {

      int c_flags = offset_flags;
      if (flags)
        c_flags |= flags;

      std::array<Vector3D, nn> *offset_array = nullptr;
      std::array<Vector3D, nn>  offset_data{};

      if (offsets.size() > 0) {
        offset_array = &offset_data;
        for (int i = 0; i < nn; ++i) {
          auto it = offsets.find(i+1);
          if (it != offsets.end())
            (*offset_array)[i] = it->second;
        }
      }

      int tag = this->getTag();

      switch (type) {          
        case TransformType::Linear_O3:
          return new LinearFrameTransf<nn, ndf> (tag, vz, offset_array, c_flags);
        case TransformType::LinearIsometric_X1:
#if 0
          return new EuclidFrameTransf<nn, ndf, LinearRankin<nn>> (tag, vz, offset_array, c_flags, rotation_type);
#else 
          return new EuclidFrameTransf<nn, ndf, LinearIsometry<nn>> (tag, vz, offset_array, c_flags);
#endif
        case TransformType::PDelta_O3:
        case TransformType::PDelta_X1: {
          bool ctan = (type == TransformType::PDelta_O3) ? false : true;
          if constexpr (nn == 2)
            return new PDeltaFrameTransf<nn, ndf> (tag, vz, offset_array, c_flags, ctan);
        }
        case TransformType::Corotational_O3:
          if constexpr (ndf == 6 && nn==2)
            return new SouzaFrameTransf<nn, ndf> (tag, vz, offset_array, c_flags);
          else 
            return new EuclidFrameTransf<nn, ndf, CrisfieldIsometry<nn,false>> (tag, vz, offset_array, c_flags, rotation_type);

        case TransformType::Corotational02_X1:
          return new EuclidFrameTransf<nn, ndf, RankinIsometry<nn>> (tag, vz, offset_array, c_flags);
        case TransformType::Corotational03_X1:
          return new EuclidFrameTransf<nn, ndf, BattiniIsometry<nn>> (tag, vz, offset_array, c_flags);
        case TransformType::Corotational04_X1:
          return new EuclidFrameTransf<nn, ndf, CrisfieldIsometry<nn,true>> (tag, vz, offset_array, c_flags);
        case TransformType::Corotational05_X1:
          return new EuclidFrameTransf<nn, ndf, CrisfieldIsometry<nn,false>> (tag, vz, offset_array, c_flags);
#if 0
        case TransformType::Corotational06_X1:
          return new EuclidFrameTransf<nn, ndf, Crisfield06<nn>> (tag, vz, offset_array, c_flags);
#endif
        case TransformType::Spherical_X1:
          return new EuclidFrameTransf<nn, ndf, SphericalIsometry<nn>> (tag, vz, offset_array, c_flags);
        case TransformType::Identity_X1:
          return new EuclidFrameTransf<nn, ndf, IdentityIsometry<nn>> (tag, vz, offset_array, c_flags);
        default:
          return nullptr;
      }
    }


    void 
    Print(OPS_Stream&s, int flag) override
    {
      if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << OPS_PRINT_JSON_MATE_INDENT << "{";
        s << "\"name\": " << this->getTag() << ", ";
        s << "\"type\": \"" << name << "\"";
        s << ", ";
        s << "\"vz\": [" << vz[0] << ", " << vz[1] << ", " << vz[2] << "]";
        if (offsets.size() > 0) {
          s << ", \"offsets\": {";
          for (auto it = offsets.begin(); it != offsets.end(); ++it) {
            s << it->first << ": [" << it->second[0] << ", " << it->second[1] << ", " << it->second[2] << "]";
            if (std::next(it) != offsets.end())
                s << ", ";
          }
        }
        s << "}";
      }
    }

    int ndm;
    int tag;
    char name[128];
    Vector3D vz;
    std::map<int, Vector3D> offsets;
    int offset_flags;
    TransformType type;
};

} // namespace OpenSees
