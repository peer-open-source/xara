/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

// Massimo Petracca - ASDEA Software, Italy (2022)
//
// Parallel3DMaterial is an aggregation
// of NDMaterials (3D only) objects all considered acting in Parallel.
//

#include <Parallel3DMaterial.h>
#include <OPS_Globals.h>
#include <DummyStream.h>
#include <MaterialResponse.h>
#include <ID.h>
#include <cmath>
#include <string>

// namespace for utilities
namespace Parallel3DUtils {

	// a custom stream to store ResponseType
	class CustomStream : public DummyStream {
	public:
		std::vector<std::string> components;
		CustomStream() = default;
		int tag(const char* name, const char* value) {
			if (strcmp(name, "ResponseType") == 0)
				components.push_back(value);
			return 0;
		};
	};

	// Response wrapper
	class ResponseWrapper {
	public:
		std::string name;
		std::vector<std::string> components;
		std::vector<Response*> responses;
		ResponseWrapper() = default;
		ResponseWrapper(std::size_t n) : responses(n, nullptr) {}
		~ResponseWrapper() {
			for (Response* ires : responses) {
				if (ires)
					delete ires;
			}
		}
	};

}


Parallel3DMaterial::Parallel3DMaterial(
	int tag,
	const std::vector<NDMaterial*>& theMaterials,
	const std::vector<double>& theWeights)
	: NDMaterial(tag, ND_TAG_Parallel3DMaterial)
	, m_materials(theMaterials.size(), nullptr)
	, m_weights(theWeights)
{
	// copy the materials
	for (std::size_t i = 0; i < theMaterials.size(); ++i) {
		NDMaterial* the_copy = theMaterials[i]->getCopy("ThreeDimensional");
		if (the_copy == 0) {
			opserr << 
				"nDMaterial Paralell3D Error: failed to get a (3D) copy of the material at location " << 
				static_cast<int>(i)+1 << " of " << static_cast<int>(theMaterials.size()) << "\n";
			exit(-1);
		}
		m_materials[i] = the_copy;
	}
	computeInitialTangent();
}


Parallel3DMaterial::Parallel3DMaterial()
	: NDMaterial(0, ND_TAG_Parallel3DMaterial)
{
}

Parallel3DMaterial::~Parallel3DMaterial()
{ 
	for (NDMaterial* item : m_materials) {
		if (item) {
			delete item;
		}
	}
}

double Parallel3DMaterial::getRho()
{
	double rho = 0.0;
	for (std::size_t i = 0; i < m_materials.size(); ++i) {
		rho += m_materials[i]->getRho() * m_weights[i];
	}
	return rho;
}

int Parallel3DMaterial::setTrialStrain(const Vector& v)
{
	m_strain = v;
	int result = 0;
	for (std::size_t i = 0; i < m_materials.size(); ++i) {
		if (!m_materials[i]->setTrialStrain(v))
			result = -1;
	}
	computeStress();
	computeTangent();
	return result;
}


const Vector &
Parallel3DMaterial::getStrain()
{
	return m_strain;
}

const Vector &Parallel3DMaterial::getStress()
{
	return m_stress;
}

const Matrix &Parallel3DMaterial::getTangent()
{
	return m_tangent;
}

const Matrix &
Parallel3DMaterial::getInitialTangent()
{
	return m_initial_tangent;
}

int
Parallel3DMaterial::commitState()
{
	// commit each material
	int res = 0;
	for (std::size_t i = 0; i < m_materials.size(); ++i) {
		if (m_materials[i]->commitState() != 0)
			res = -1;
	}
	// commit this
	m_strain_commit = m_strain;
	// re-compute homogenized stress and tangent
	computeStress();
	computeTangent();
	// done
	return res;
}

int 
Parallel3DMaterial::revertToLastCommit()
{
	// revert each material
	int res = 0;
	for (std::size_t i = 0; i < m_materials.size(); ++i) {
		if (m_materials[i]->revertToLastCommit() != 0)
			res = -1;
	}
	// revert this
	m_strain = m_strain_commit;
	// re-compute homogenized stress and tangent
	computeStress();
	computeTangent();
	// done
	return res;
}

int Parallel3DMaterial::revertToStart()
{
	int res = 0;
	// only if not called by the initial state analysis off command
	if (!ops_InitialStateAnalysis) { 
		m_strain.Zero();
		m_strain_commit.Zero();
		m_stress.Zero();
		m_tangent.Zero();
		for (std::size_t i = 0; i < m_materials.size(); ++i) {
			if (m_materials[i]->revertToStart() != 0)
				res = -1;
		}
	}
	return res;
}

NDMaterial* Parallel3DMaterial::getCopy()
{
	return new Parallel3DMaterial(getTag(), m_materials, m_weights);
}

NDMaterial* Parallel3DMaterial::getCopy(const char* code)
{
	if (strcmp(code, "ThreeDimensional") == 0)
		return getCopy();
	return NDMaterial::getCopy(code);
}

const char* Parallel3DMaterial::getType() const
{
	return "ThreeDimensional";
}

int Parallel3DMaterial::getOrder() const
{
	return 6;
}

void
Parallel3DMaterial::Print(OPS_Stream &s, int flag)
{
	if (flag == OPS_PRINT_PRINTMODEL_JSON) {
		s << OPS_PRINT_JSON_MATE_INDENT << "{";
		s << "\"name\": " << this->getTag() << ", ";
		s << "\"type\": \"" << this->getClassType() << "\", ";
		s << "\"materials\": [";
		for (std::size_t i = 0; i < m_materials.size(); ++i) {
			if (i > 0)
				s << ", ";
			s << m_materials[i]->getTag();
		}
		s << "]";
		s << "}";
	}
	else {
		s << "Parallel3D Material, tag: " << this->getTag() << "\n";
	}
}


int 
Parallel3DMaterial::setParameter(const char** argv, int argc, Parameter& param)
{
	// forward to the sub-materials
	int res = -1;
	for (NDMaterial* item : m_materials) {
		if (item->setParameter(argv, argc, param) == 0)
			res = 0;
	}
	return res;
}

Response* 
Parallel3DMaterial::setResponse(const char** argv, int argc, OPS_Stream& output)
{
	if (argc > 0) {
		if (strcmp(argv[0], "material") == 0) {
			if (argc > 2) {
				int imat = atoi(argv[1]) - 1;
				if (imat >= 0 && imat < static_cast<int>(m_materials.size())) {
					return m_materials[static_cast<std::size_t>(imat)]->setResponse(&argv[2], argc - 2, output);
				}
			}
		}
		else if (strcmp(argv[0], "homogenized") == 0 && m_materials.size() > 0) {
			if (argc > 1) {
				std::string name = argv[1];
				std::shared_ptr<Parallel3DUtils::ResponseWrapper> wres;
				int wres_id = 0;
				// get from map ...
				for (auto& item : m_response_map) {
					if (item.second->name == name) {
						wres = item.second;
						wres_id = item.first;
						break;
					}
				}
				// ... or try make it and map it (generate id >= 1000)
				if (wres == nullptr) {
					wres = std::make_shared<Parallel3DUtils::ResponseWrapper>(m_materials.size());
					wres_id = m_response_map.size() > 0 ? m_response_map.rbegin()->first + 1 : 1000;
					wres->name = name;
					int response_size = 0;
					for (std::size_t i = 0; i < m_materials.size(); ++i) {
						NDMaterial* imat = m_materials[i];
						Parallel3DUtils::CustomStream ds;
						Response* ires = imat->setResponse(&argv[1], argc - 1, ds);
						if (ires) {
							int ires_size = ires->getInformation().getData().Size();
							if (response_size == 0)
								response_size = ires_size;
							if (ires_size == 0 || ires_size != response_size) {
								// validity check
								response_size = 0;
								wres = nullptr;
								break;
							}
							if (response_size > 0 && 
								wres->components.size() == 0 && 
								ds.components.size() == static_cast<std::size_t>(response_size)) {
								wres->components = ds.components;
							}
							wres->responses[i] = ires;
						}
					}
					// last validity check
					if (response_size == 0)
						wres = nullptr;
					// map it
					if (wres)
						m_response_map[wres_id] = wres;
				}
				// go on if valid
				if (wres) {
					output.tag("NdMaterialOutput");
					output.attr("matType", getClassType());
					output.attr("matTag", getTag());
					for (const auto& item : wres->components)
						output.tag("ResponseType", item.c_str());
					Vector data(static_cast<int>(wres->components.size()));
					MaterialResponse<NDMaterial>* resp = new MaterialResponse<NDMaterial>(this, wres_id, data);
					output.endTag();
					return resp;
				}
			}
		}
	}
	return NDMaterial::setResponse(argv, argc, output);
}

int Parallel3DMaterial::getResponse(int responseID, Information& matInformation)
{
	// check if it is a homogenized response
	auto iter = m_response_map.find(responseID);
	if (iter != m_response_map.end()) {
		auto wres = iter->second;
		if (matInformation.theVector.Size() > 0) {
			matInformation.theVector.Zero();
			double wsum = 0.0;
			for (std::size_t i = 0; i < m_materials.size(); ++i) {
				if (wres->responses[i] == nullptr) continue;
				if (wres->responses[i]->getResponse() < 0) continue;
				const Vector& idata = wres->responses[i]->getInformation().getData();
				if (idata.Size() == matInformation.theVector.Size()) {
					matInformation.theVector.addVector(1.0, idata, m_weights[i]);
				}
				wsum += m_weights[i];
			}
			if (wsum > 0.0)
				(matInformation.theVector) /= wsum;
			return 0;
		}
	}
	// default
	return NDMaterial::getResponse(responseID, matInformation);
}

void Parallel3DMaterial::computeInitialTangent()
{
	m_initial_tangent.Zero();
	for (std::size_t i = 0; i < m_materials.size(); ++i) {
		m_initial_tangent.addMatrix(1.0, m_materials[i]->getInitialTangent(), m_weights[i]);
	}
}

void Parallel3DMaterial::computeTangent()
{
	m_tangent.Zero();
	for (std::size_t i = 0; i < m_materials.size(); ++i) {
		m_tangent.addMatrix(1.0, m_materials[i]->getTangent(), m_weights[i]);
	}
}

void Parallel3DMaterial::computeStress()
{
	m_stress.Zero();
	for (std::size_t i = 0; i < m_materials.size(); ++i) {
		m_stress.addVector(1.0, m_materials[i]->getStress(), m_weights[i]);
	}
}

