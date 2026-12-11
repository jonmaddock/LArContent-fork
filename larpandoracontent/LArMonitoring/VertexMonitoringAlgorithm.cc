/**
 *  @file   larpandoracontent/LArMonitoring/VertexMonitoringAlgorithm.cc
 *
 *  @brief  Implementation of the particle visualisation algorithm.
 *
 *  $Log: $
 */

#include "Pandora/AlgorithmHeaders.h"

#include "larpandoracontent/LArMonitoring/VertexMonitoringAlgorithm.h"

#include "larpandoracontent/LArHelpers/LArGeometryHelper.h"
#include "larpandoracontent/LArHelpers/LArInteractionTypeHelper.h"
#include "larpandoracontent/LArHelpers/LArMCParticleHelper.h"
#include "larpandoracontent/LArHelpers/LArPfoHelper.h"
#include "larpandoracontent/LArHelpers/LArVertexHelper.h"
#include "larpandoracontent/LArObjects/LArEventTopology.h"

using namespace pandora;

namespace lar_content
{

VertexMonitoringAlgorithm::VertexMonitoringAlgorithm() :
    m_visualize{true},
    m_eventNumber{0},
    m_TTreeName{"myVertexTree"}
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

VertexMonitoringAlgorithm::~VertexMonitoringAlgorithm()
{
    PANDORA_MONITORING_API(SaveTree(this->GetPandora(), m_TTreeName, m_TTreeName + ".root", "UPDATE"));
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode VertexMonitoringAlgorithm::Run()
{

    std::cout << "\nVertexMonitoringAlgorithm\n";
    std::cout << "Run = " << this->GetPandora().GetRun() << "\n";
    std::cout << "Subrun = " << this->GetPandora().GetSubrun() << "\n";
    // True event number
    m_eventNumber = this->GetPandora().GetEvent();
    std::cout << "Event " << m_eventNumber << "\n";
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_TTreeName, "event", m_eventNumber));

    if (m_visualize)
    {
        PANDORA_MONITORING_API(SetEveDisplayParameters(this->GetPandora(), true, DETECTOR_VIEW_XZ, -1, 1, 1));
    }

    const LArTPCMap &larTPCMap(this->GetPandora().GetGeometry()->GetLArTPCMap());
    float tpcMinX{std::numeric_limits<float>::max()}, tpcMaxX{-std::numeric_limits<float>::max()};
    float tpcMinY{std::numeric_limits<float>::max()}, tpcMaxY{-std::numeric_limits<float>::max()};
    float tpcMinZ{std::numeric_limits<float>::max()}, tpcMaxZ{-std::numeric_limits<float>::max()};

    for (const auto &[volumeId, pLArTPC] : larTPCMap)
    {
        const float centreX{pLArTPC->GetCenterX()}, halfWidthX{0.5f * pLArTPC->GetWidthX()};
        const float centreY{pLArTPC->GetCenterY()}, halfWidthY{0.5f * pLArTPC->GetWidthY()};
        const float centreZ{pLArTPC->GetCenterZ()}, halfWidthZ{0.5f * pLArTPC->GetWidthZ()};
        tpcMinX = std::min(tpcMinX, centreX - halfWidthX);
        tpcMaxX = std::max(tpcMaxX, centreX + halfWidthX);
        tpcMinY = std::min(tpcMinY, centreY - halfWidthY);
        tpcMaxY = std::max(tpcMaxY, centreY + halfWidthY);
        tpcMinZ = std::min(tpcMinZ, centreZ - halfWidthZ);
        tpcMaxZ = std::max(tpcMaxZ, centreZ + halfWidthZ);
    }

    const MCParticleList *pMCParticleList{nullptr};
    // True particles
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, m_mCParticleListName, pMCParticleList));

    // Reco vertices?
    const VertexList *pVertexList{nullptr};

    // BDT vertexing can fail
    // Write out tree even if no vertex so this can be recorded
    if (PandoraContentApi::GetList(*this, m_vertexListName, pVertexList) == STATUS_CODE_NOT_INITIALIZED)
    {
        PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_TTreeName, "E", -1.0));
        PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_TTreeName, "vertexDeltaR", -1.0));
        PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_TTreeName, "trueVertexInDetectorVolume", 1));
        PANDORA_MONITORING_API(FillTree(this->GetPandora(), m_TTreeName));
        // Exit if no vertex in list
        return STATUS_CODE_SUCCESS;
    }
    // Otherwise a reco vertex exists
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, m_vertexListName, pVertexList));
    std::cout << "Number of vertices: " << pVertexList->size() << std::endl;

    // Hits
    const CaloHitList *pHitListU{nullptr}, *pHitListV{nullptr}, *pHitListW{nullptr};
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, "CaloHitListU", pHitListU));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, "CaloHitListV", pHitListV));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, "CaloHitListW", pHitListW));

    MCParticleList neutrinos;
    for (const MCParticle *const pMC : *pMCParticleList)
    {
        // True particles with no parent
        if (!pMC->GetParentList().empty())
            continue;
        const int pdg{std::abs(pMC->GetParticleId())};
        // Check if neutrino
        if (pdg == 12 || pdg == 14 || pdg == 16)
        {
            // Get true vertex
            const CartesianVector &vertex{pMC->GetVertex()};
            std::cout << "Found a neutrino... ";
            // Filter out nus outside detector volume
            if (vertex.GetX() < tpcMinX || vertex.GetX() > tpcMaxX || vertex.GetY() < tpcMinY || vertex.GetY() > tpcMaxY ||
                vertex.GetZ() < tpcMinZ || vertex.GetZ() > tpcMaxZ)
            {
                // Don't discard: record outside detector volume
                std::cout << "Dirt" << std::endl;
            }
            else
            {
                std::cout << "Beam" << std::endl;
            }
            neutrinos.emplace_back(pMC);
        }
    }

    // Find true particle (MCParticle) associated with hit (CaloHit), then separate out hits due to cosmics
    CaloHitList cosmicHitsU, cosmicHitsV, cosmicHitsW;
    for (const CaloHit *const pCaloHit : *pHitListU)
    {
        try
        {
            const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
            const MCParticle *pRoot{pMC};
            while (!pRoot->GetParentList().empty())
                pRoot = pRoot->GetParentList().front();
            // If parent particle is not neutrino, assume cosmic
            if (std::find(neutrinos.begin(), neutrinos.end(), pRoot) == neutrinos.end())
                cosmicHitsU.emplace_back(pCaloHit);
        }
        catch (StatusCodeException &e)
        {
        }
    }
    for (const CaloHit *const pCaloHit : *pHitListV)
    {
        try
        {
            const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
            const MCParticle *pRoot{pMC};
            while (!pRoot->GetParentList().empty())
                pRoot = pRoot->GetParentList().front();
            if (std::find(neutrinos.begin(), neutrinos.end(), pRoot) == neutrinos.end())
                cosmicHitsV.emplace_back(pCaloHit);
        }
        catch (StatusCodeException &e)
        {
        }
    }
    for (const CaloHit *const pCaloHit : *pHitListW)
    {
        try
        {
            const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
            const MCParticle *pRoot{pMC};
            while (!pRoot->GetParentList().empty())
                pRoot = pRoot->GetParentList().front();
            if (std::find(neutrinos.begin(), neutrinos.end(), pRoot) == neutrinos.end())
                cosmicHitsW.emplace_back(pCaloHit);
        }
        catch (StatusCodeException &e)
        {
        }
    }

    // Get true vertices of nus
    // Loop over true vertices
    for (const MCParticle *const pNu : neutrinos)
    {
        const LArTransformationPlugin *pTransform{this->GetPandora().GetPlugins()->GetLArTransformationPlugin()};
        const CartesianVector &trueVertex{pNu->GetVertex()};
        const CartesianVector tu(trueVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoU(trueVertex.GetY(), trueVertex.GetZ())));
        const CartesianVector tv(trueVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoV(trueVertex.GetY(), trueVertex.GetZ())));
        const CartesianVector tw(trueVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoW(trueVertex.GetY(), trueVertex.GetZ())));

        // Again, find true particle (MCParticle) associated with hit (CaloHit), then separate out hits due to nus
        CaloHitList nuHitsU, nuHitsV, nuHitsW;
        for (const CaloHit *const pCaloHit : *pHitListU)
        {
            try
            {
                const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
                const MCParticle *pRoot{pMC};
                while (!pRoot->GetParentList().empty())
                    pRoot = pRoot->GetParentList().front();
                if (pNu == pRoot)
                    nuHitsU.emplace_back(pCaloHit);
            }
            catch (StatusCodeException &e)
            {
            }
        }
        for (const CaloHit *const pCaloHit : *pHitListV)
        {
            try
            {
                const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
                const MCParticle *pRoot{pMC};
                while (!pRoot->GetParentList().empty())
                    pRoot = pRoot->GetParentList().front();
                if (pNu == pRoot)
                    nuHitsV.emplace_back(pCaloHit);
            }
            catch (StatusCodeException &e)
            {
            }
        }
        for (const CaloHit *const pCaloHit : *pHitListW)
        {
            try
            {
                const MCParticle *const pMC{MCParticleHelper::GetMainMCParticle(pCaloHit)};
                const MCParticle *pRoot{pMC};
                while (!pRoot->GetParentList().empty())
                    pRoot = pRoot->GetParentList().front();
                if (pNu == pRoot)
                    nuHitsW.emplace_back(pCaloHit);
            }
            catch (StatusCodeException &e)
            {
            }
        }

        // TODO Sort duplicated nested looping
        // TODO Handle multiple nu case
        for (const Vertex *const pRecoVertex : *pVertexList)
        {
            const CartesianVector &recoVertex{pRecoVertex->GetPosition()};
            // Write out nu info
            std::cout << "Found a neutrino with:" << std::endl;
            std::cout << "   PDG: " << pNu->GetParticleId() << " E: " << pNu->GetEnergy() << std::endl;
            std::cout << "   Vtx: (" << trueVertex.GetX() << "," << trueVertex.GetY() << "," << trueVertex.GetZ() << ")" << std::endl;
            std::cout << "   (" << nuHitsU.size() << "," << nuHitsV.size() << "," << nuHitsW.size() << ") hits" << std::endl;

            // Find delta_r for true - reco vertex
            float vertexDeltaR{(trueVertex - recoVertex).GetMagnitude()};
            std::cout << "vertexDeltaR = " << vertexDeltaR << std::endl;

            // Record if outside detector volume
            bool trueVertexInDetectorVolume{true};
            if (trueVertex.GetX() < tpcMinX || trueVertex.GetX() > tpcMaxX || trueVertex.GetY() < tpcMinY || trueVertex.GetY() > tpcMaxY ||
                trueVertex.GetZ() < tpcMinZ || trueVertex.GetZ() > tpcMaxZ)
            {
                trueVertexInDetectorVolume = false;
            }

            // Start building up TTree
            PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_TTreeName, "E", pNu->GetEnergy()));
            // TODO Number of nus to TTree
            // Usually true and reco vertices lists of length 1
            // Might need to use nearest match?
            PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_TTreeName, "vertexDeltaR", vertexDeltaR));
            // Can't write bool to TTree
            int trueVertexInDetectorVolumeInt = trueVertexInDetectorVolume;
            PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_TTreeName, "trueVertexInDetectorVolume", trueVertexInDetectorVolumeInt));
            PANDORA_MONITORING_API(FillTree(this->GetPandora(), m_TTreeName));
        }

        // Event display UI
        if (m_visualize)
        {
            Color color{RED};
            if (m_vertexListName.find("Pass") != std::string::npos)
                color = GREEN;
            CartesianPointVector recoVerticesU, recoVerticesV, recoVerticesW;
            // Loop over reco vertices
            for (const Vertex *const pVertex : *pVertexList)
            {
                // Don't use the loop if we're back in the master instance
                if (m_vertexListName == "RecreatedVertices")
                    continue;
                const CartesianVector &recoVertex{pVertex->GetPosition()};
                recoVerticesU.emplace_back(
                    CartesianVector(recoVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoU(recoVertex.GetY(), recoVertex.GetZ()))));
                recoVerticesV.emplace_back(
                    CartesianVector(recoVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoV(recoVertex.GetY(), recoVertex.GetZ()))));
                recoVerticesW.emplace_back(
                    CartesianVector(recoVertex.GetX(), 0.f, static_cast<float>(pTransform->YZtoW(recoVertex.GetY(), recoVertex.GetZ()))));
            }

            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &nuHitsU, "nu_hits_u", BLACK));
            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &cosmicHitsU, "cosmic_hits_u", GRAY));
            PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &tu, "tvx_u", BLUE, 2));
            if (!recoVerticesU.empty())
            {
                int i{0};
                for (const CartesianVector &r : recoVerticesU)
                {
                    PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &r, std::to_string(i) + ": rvx_u", color, 2));
                    ++i;
                }
            }
            PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));

            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &nuHitsV, "nu_hits_v", BLACK));
            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &cosmicHitsV, "cosmic_hits_v", GRAY));
            PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &tv, "tvx_v", BLUE, 2));
            if (!recoVerticesV.empty())
            {
                int i{0};
                for (const CartesianVector &r : recoVerticesV)
                {
                    PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &r, std::to_string(i) + ": rvx_v", color, 2));
                    ++i;
                }
            }

            PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));

            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &nuHitsW, "nu_hits_w", BLACK));
            PANDORA_MONITORING_API(VisualizeCaloHits(this->GetPandora(), &cosmicHitsW, "cosmic_hits_w", GRAY));
            PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &tw, "tvx_w", BLUE, 2));
            if (!recoVerticesW.empty())
            {
                int i{0};
                for (const CartesianVector &r : recoVerticesW)
                {
                    PANDORA_MONITORING_API(AddMarkerToVisualization(this->GetPandora(), &r, std::to_string(i) + ": rvx_w", color, 2));
                    ++i;
                }
            }

            PANDORA_MONITORING_API(ViewEvent(this->GetPandora()));
        }
    }

    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode VertexMonitoringAlgorithm::ReadSettings(const TiXmlHandle xmlHandle)
{
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "Visualize", m_visualize));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "MCParticleListName", m_mCParticleListName));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "VertexListName", m_vertexListName));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "TTreeName", m_TTreeName));
    return STATUS_CODE_SUCCESS;
}

} // namespace lar_content
