#include <iostream>
#include <fstream>
#include "CaloAna.h"
using namespace std;

  CaloAna::CaloAna(const std::string& name, const char* outname, bool _isMC)
: SubsysReco(name)
  , detector("HCALIN")
{
  outfilename = Form("%s",outname);
  isMC = _isMC;
}

CaloAna::~CaloAna()
{
    //delete hm;
    delete towerntuple;
}

int CaloAna::Init(PHCompositeNode*)
{ 
  triggeranalyzer = new TriggerAnalyzer();
  triggeranalyzer->UseEmulator(useEmulator);
  m_vertex_type_sel.clear();
  m_vertex_type_sel.push_back(GlobalVertex::MBD);
  try {
    InitOutputFile();
    InitTree();
    std::ifstream infile("/sphenix/user/samfred/projects/mbdt0/histmaking/MbdOut.corr");
    if(!infile) {
      std::cerr << "Cannot open file\n";
      return 1;
    }

    int run;
    double val;
    while (infile >> run >> val) {
      mbd_t0_corr[run] = val;
    }

  }  
  catch (const std::exception& e){
    std::cerr << "CaloAna::Init - Exception during init! For " << e.what() << " return -1" << std::endl;
    return -1;
  }
  return 0;
}

void CaloAna::InitOutputFile(){
  std::cout << "output filename : " << outfilename.c_str() << std::endl;
  outfile = new TFile(outfilename.c_str(), "RECREATE");
  if(!outfile || outfile->IsZombie()){
    throw std::runtime_error("Failed open file");
  }
}

void CaloAna::InitTree(){
    towerntuple = new TTree("towerntup", "Ntuple");
    towerntuple->Branch("RunNumber",&m_run_number);
    towerntuple->Branch("vz",&vz);
    towerntuple->Branch("centbin",&centbin);
    towerntuple->Branch("isMinBias",&isMinBias);
    towerntuple->Branch("mbd_nhits_south",&m_mbd_hits_south);
    towerntuple->Branch("mbd_nhits_north",&m_mbd_hits_north);
    towerntuple->Branch("mbd_charge_south",&m_mbd_charge_south);
    towerntuple->Branch("mbd_charge_north",&m_mbd_charge_north);
    towerntuple->Branch("mbd_time_south",&m_mbd_time_south);
    towerntuple->Branch("mbd_time_north",&m_mbd_time_north);
    towerntuple->Branch("mbd_mean_time",&m_mbd_mean_time);
    towerntuple->Branch("totalemcalenergy",&totalemcalenergy);
    towerntuple->Branch("totalihcalenergy",&totalihcalenergy);
    towerntuple->Branch("totalohcalenergy",&totalohcalenergy);
    towerntuple->Branch("totalemcal_et",&totalemcal_et);
    towerntuple->Branch("totalihcal_et",&totalihcal_et);
    towerntuple->Branch("totalohcal_et",&totalohcal_et);
    if(isMC){
      towerntuple->Branch("truth_sumet",&truth_sumet);
    }

    if(doZDC){
      towerntuple->Branch("zdc_energy_south",&m_zdc_energy_south);
      towerntuple->Branch("zdc_energy_north",&m_zdc_energy_north);
    }

    if(isMC){
      towerntuple->Branch("truth_vz", &truth_vz, "truth_vz/F");
      towerntuple->Branch("truth_vx", &truth_vx, "truth_vx/F");
      towerntuple->Branch("truth_vy", &truth_vy, "truth_vy/F");
      towerntuple->Branch("ncoll", &ncoll, "ncoll/I");
      towerntuple->Branch("npart", &npart, "npart/I");
      towerntuple->Branch("bimp", &bimp, "bimp/F");
    }
    
    if(!isMC){
      towerntuple->Branch("ScaledTriggerBit",ScaledTriggerBit,"ScaledTriggerBit[64]/O");
      towerntuple->Branch("LiveTriggerBit",LiveTriggerBit,"LiveTriggerBit[64]/O");
    }
/*
    towerntuple->Branch("nClusters",&nClusters, "nClusters/S");
    towerntuple->Branch("cluster_eta",cluster_eta,"cluster_eta[nClusters]/F");
    towerntuple->Branch("cluster_phi",cluster_phi,"cluster_phi[nClusters]/F");
    towerntuple->Branch("cluster_e",cluster_e,"cluster_e[nClusters]/F");
    towerntuple->Branch("cluster_meantime",cluster_meantime,"cluster_meantime[nClusters]/F");
    towerntuple->Branch("cluster_drad",cluster_drad,"cluster_drad[nClusters]/F");
    towerntuple->Branch("cluster_e11e33",cluster_e11e33,"cluster_e11e33[nClusters]/F");
    towerntuple->Branch("cluster_e32e35",cluster_e32e35,"cluster_e32e35[nClusters]/F");
    towerntuple->Branch("cluster_et1",cluster_et1,"cluster_et1[nClusters]/F");
    towerntuple->Branch("cluster_weta_cogx",cluster_weta_cogx,"cluster_weta_cogx[nClusters]/F");
    towerntuple->Branch("cluster_wphi_cogx",cluster_wphi_cogx,"cluster_wphi_cogx[nClusters]/F");
    towerntuple->Branch("cluster_iso03_emcal",cluster_iso03_emcal,"cluster_iso03_emcal[nClusters]/F");
    towerntuple->Branch("cluster_iso03_ihcal",cluster_iso03_ihcal,"cluster_iso03_ihcal[nClusters]/F");
    towerntuple->Branch("cluster_iso03_ohcal",cluster_iso03_ohcal,"cluster_iso03_ohcal[nClusters]/F");
    towerntuple->Branch("cluster_iso04_emcal",cluster_iso04_emcal,"cluster_iso04_emcal[nClusters]/F");
    towerntuple->Branch("cluster_iso04_ihcal",cluster_iso04_ihcal,"cluster_iso04_ihcal[nClusters]/F");
    towerntuple->Branch("cluster_iso04_ohcal",cluster_iso04_ohcal,"cluster_iso04_ohcal[nClusters]/F");
*/

    if(doClusters){
      towerntuple->Branch("nClustersMother",&nClustersMother, "nClustersMother/S");
      towerntuple->Branch("cluster_mother_eta",cluster_mother_eta,"cluster_mother_eta[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_phi",cluster_mother_phi,"cluster_mother_phi[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_e",cluster_mother_e,"cluster_mother_e[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_meantime",cluster_mother_meantime,"cluster_mother_meantime[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_drad",cluster_mother_drad,"cluster_mother_drad[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_e11e33",cluster_mother_e11e33,"cluster_mother_e11e33[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_e32e35",cluster_mother_e32e35,"cluster_mother_e32e35[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_et1",cluster_mother_et1,"cluster_mother_et1[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_weta_cogx",cluster_mother_weta_cogx,"cluster_mother_weta_cogx[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_wphi_cogx",cluster_mother_wphi_cogx,"cluster_mother_wphi_cogx[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso03_emcal",cluster_mother_iso03_emcal,"cluster_mother_iso03_emcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso03_ihcal",cluster_mother_iso03_ihcal,"cluster_mother_iso03_ihcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso03_ohcal",cluster_mother_iso03_ohcal,"cluster_mother_iso03_ohcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso04_emcal",cluster_mother_iso04_emcal,"cluster_mother_iso04_emcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso04_ihcal",cluster_mother_iso04_ihcal,"cluster_mother_iso04_ihcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso04_ohcal",cluster_mother_iso04_ohcal,"cluster_mother_iso04_ohcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso03_sub_emcal",cluster_mother_iso03_sub_emcal,"cluster_mother_iso03_sub_emcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso03_sub_ihcal",cluster_mother_iso03_sub_ihcal,"cluster_mother_iso03_sub_ihcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso03_sub_ohcal",cluster_mother_iso03_sub_ohcal,"cluster_mother_iso03_sub_ohcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso04_sub_emcal",cluster_mother_iso04_sub_emcal,"cluster_mother_iso04_sub_emcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso04_sub_ihcal",cluster_mother_iso04_sub_ihcal,"cluster_mother_iso04_sub_ihcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_iso04_sub_ohcal",cluster_mother_iso04_sub_ohcal,"cluster_mother_iso04_sub_ohcal[nClustersMother]/f");
      towerntuple->Branch("cluster_mother_bdt",cluster_mother_bdt,"cluster_mother_bdt[nClustersMother]/f");
    }

    if(_enablemesoninfo){
      towerntuple->Branch("nPairs",&nPairs, "nPairs/S");
      towerntuple->Branch("diphoton_e",diphoton_e,"diphoton_e[nPairs]/f");
      towerntuple->Branch("diphoton_m",diphoton_m,"diphoton_m[nPairs]/f");
      towerntuple->Branch("diphoton_eta",diphoton_eta,"diphoton_eta[nPairs]/f");
      towerntuple->Branch("diphoton_phi",diphoton_phi,"diphoton_phi[nPairs]/f");
      towerntuple->Branch("diphoton_idx1",diphoton_idx1,"diphoton_idx1[nPairs]/S");
      towerntuple->Branch("diphoton_idx2",diphoton_idx2,"diphoton_idx2[nPairs]/S");
      towerntuple->Branch("diphoton_e1",diphoton_e1,"diphoton_e1[nPairs]/f");
      towerntuple->Branch("diphoton_eta1",diphoton_eta1,"diphoton_eta1[nPairs]/f");
      towerntuple->Branch("diphoton_phi1",diphoton_phi1,"diphoton_phi1[nPairs]/f");
      towerntuple->Branch("diphoton_e2",diphoton_e2,"diphoton_e2[nPairs]/f");
      towerntuple->Branch("diphoton_eta2",diphoton_eta2,"diphoton_eta2[nPairs]/f");
      towerntuple->Branch("diphoton_phi2",diphoton_phi2,"diphoton_phi2[nPairs]/f");
    }

    if(doJets){
      towerntuple->Branch("nJets",&nJets,"nJets/S");
      towerntuple->Branch("jet_e",jet_e,"jet_e[nJets]/f");
      towerntuple->Branch("jet_pt",jet_pt,"jet_pt[nJets]/f");
      towerntuple->Branch("jet_eta",jet_eta,"jet_eta[nJets]/f");
      towerntuple->Branch("jet_phi",jet_phi,"jet_phi[nJets]/f");
      towerntuple->Branch("jet_meantime",jet_meantime,"jet_meantime[nJets]/f");
      towerntuple->Branch("jetfrac_ihcal",m_jetfrac_ihcal,"jetfrac_ihcal[nJets]/f");
      towerntuple->Branch("jetfrac_ohcal",m_jetfrac_ohcal,"jetfrac_ohcal[nJets]/f");
      towerntuple->Branch("jetfrac_emcal",m_jetfrac_emcal,"jetfrac_emcal[nJets]/f");
      towerntuple->Branch("jet_calib_pt",jet_calib_pt,"jet_calib_pt[nJets]/f");

      towerntuple->Branch("nJetsSub",&nJetsSub,"nJetsSub/S");
      towerntuple->Branch("jet_sub_e",jet_sub_e,"jet_sub_e[nJetsSub]/f");
      towerntuple->Branch("jet_sub_pt",jet_sub_pt,"jet_sub_pt[nJetsSub]/f");
      towerntuple->Branch("jet_sub_eta",jet_sub_eta,"jet_sub_eta[nJetsSub]/f");
      towerntuple->Branch("jet_sub_phi",jet_sub_phi,"jet_sub_phi[nJetsSub]/f");
      towerntuple->Branch("jet_sub_meantime",jet_sub_meantime,"jet_sub_meantime[nJetsSub]/f");
      towerntuple->Branch("jetfrac_sub_ihcal",m_jet_subfrac_ihcal,"jetfrac_sub_ihcal[nJetsSub]/f");
      towerntuple->Branch("jetfrac_sub_ohcal",m_jet_subfrac_ohcal,"jetfrac_sub_ohcal[nJetsSub]/f");
      towerntuple->Branch("jetfrac_sub_emcal",m_jet_subfrac_emcal,"jetfrac_sub_emcal[nJetsSub]/f"); 
      towerntuple->Branch("jet_sub_calib_pt",jet_sub_calib_pt,"jet_sub_calib_pt[nJetsSub]/f");  
      towerntuple->Branch("jet_sub_UE_emcal",jet_sub_UE_emcal,"jet_sub_UE_emcal[nJetsSub]/f");
      towerntuple->Branch("jet_sub_UE_ihcal",jet_sub_UE_ihcal,"jet_sub_UE_ihcal[nJetsSub]/f");
      towerntuple->Branch("jet_sub_UE_ohcal",jet_sub_UE_ohcal,"jet_sub_UE_ohcal[nJetsSub]/f");
      towerntuple->Branch("isdijet",&isdijet,"isdijet/O");
      if(isMC)
      {
        towerntuple->Branch("nTruthJets",&nTruthJets,"nTruthJets/S");
        towerntuple->Branch("truth_jet_e",truth_jet_e,"truth_jet_e[nTruthJets]/f");
        towerntuple->Branch("truth_jet_pt",truth_jet_pt,"truth_jet_pt[nTruthJets]/f");
        towerntuple->Branch("truth_jet_eta",truth_jet_eta,"truth_jet_eta[nTruthJets]/f");
        towerntuple->Branch("truth_jet_phi",truth_jet_phi,"truth_jet_phi[nTruthJets]/f");
      }
    }
    /*
    if(isMC){
      towerntuple->Branch("truth_vz",&truth_vz);
      towerntuple->Branch("truthpar_n",&truthpar_n,"truthpar_n/S");
      towerntuple->Branch("truth_id",truth_id,"truth_id[truthpar_n]/S");
      towerntuple->Branch("truth_e",truth_e,"truth_e[truthpar_n]/f");
      towerntuple->Branch("truth_eta",truth_eta,"truth_eta[truthpar_n]/f");
      towerntuple->Branch("truth_phi",truth_phi,"truth_phi[truthpar_n]/f");
      if(_enablemesoninfo){
        towerntuple->Branch("truth_e1",truth_e1,"truth_e1[truthpar_n]/f");
        towerntuple->Branch("truth_eta1",truth_eta1,"truth_eta1[truthpar_n]/f");
        towerntuple->Branch("truth_phi1",truth_phi1,"truth_phi1[truthpar_n]/f");
        towerntuple->Branch("truth_e2",truth_e2,"truth_e2[truthpar_n]/f");
        towerntuple->Branch("truth_eta2",truth_eta2,"truth_eta2[truthpar_n]/f");
        towerntuple->Branch("truth_phi2",truth_phi2,"truth_phi2[truthpar_n]/f");
        towerntuple->Branch("truth_found_diphotondecay",found_diphotondecay,"truth_found_diphotondecay[truthpar_n]/O");
        towerntuple->Branch("truth_found_3pi0decay",found_3pi0decay,"truth_found_3pi0decay[truthpar_n]/O");
        towerntuple->Branch("truth_found_pi0pipmdecay",found_pi0pipmdecay,"truth_found_pi0pipmdecay[truthpar_n]/O");
        towerntuple->Branch("truth_isconverted",isconverted,"truth_isconverted[truthpar_n]/O");
        towerntuple->Branch("truth_isconverted1",isconverted1,"truth_isconverted1[truthpar_n]/O");
        towerntuple->Branch("truth_isconverted2",isconverted2,"truth_isconverted2[truthpar_n]/O");
      }
    }
    */
}

int CaloAna::process_event(PHCompositeNode* topNode)
{
    if(!topNode){
      std::cerr << "CaloAna::Init - topnode PHCompositeNode not valid! return -1" << std::endl;
      return -1;
    }
    if(count % 100 == 0) std::cout << "event : " << count  << std::endl;
    count++;
    process_towers(topNode);
    return Fun4AllReturnCodes::EVENT_OK;
}

int CaloAna::process_towers(PHCompositeNode* topNode)
{
  if(!topNode){
    std::cerr << "CaloAna::process_towers - topnode not valid! return -1" << std::endl;
    return -1;
  }
  
  ProcessGlobalEventInfo(topNode);
  
  if(!isMC)
  { 
    if(!doMBEventsOnly){
      if(doJets){
        if(ScaledTriggerBit[22] ==0 && ScaledTriggerBit[18]==0) return Fun4AllReturnCodes::ABORTEVENT;
        if(nJetsSub==0) return Fun4AllReturnCodes::ABORTEVENT;
      }
      else if(!doJets){
        if(doMBvar && ScaledTriggerBit[12] ==0 && ScaledTriggerBit[14]==0) return Fun4AllReturnCodes::ABORTEVENT;
      }
    }
    else if(doMBEventsOnly){
      if(ScaledTriggerBit[12] ==0 && ScaledTriggerBit[14]==0) return Fun4AllReturnCodes::ABORTEVENT;
    }
  }

  if(isMC){
    if(_enablemesoninfo) ProcessFillTruthMesonParticle(topNode,truth_vz);
    if(_directphotoninfo){
      m_genevtmap = findNode::getClass<PHHepMCGenEventMap>(topNode,"PHHepMCGenEventMap");
      m_truthinfo = findNode::getClass<PHG4TruthInfoContainer>(topNode,"G4TruthInfo");
      if(!m_genevtmap || !m_truthinfo) return Fun4AllReturnCodes::ABORTEVENT;
      ProcessFillTruthPhotonParticle(truth_vz);
    }
    ProcessFillSumEtTruth(topNode);
  }
  if(IsVtxCut && !isMC){
    if(fabs(vz)>vzcut) return Fun4AllReturnCodes::ABORTEVENT;
  }

  m_mbd_hits_south = 0;
  m_mbd_hits_north = 0;
  if(isMC){
    MbdPmtSimContainerV1 * mbdsims =  static_cast<MbdPmtSimContainerV1*>(findNode::getClass<MbdPmtSimContainerV1>(topNode, "MbdPmtContainer"));
    if(mbdsims){
      for (int ipmt=0; ipmt < 128; ipmt++){
        float q = mbdsims->get_pmt(ipmt)->get_q();
        if(ipmt < 64) {
          if(q > _mbd_charge_threshold) {
            m_mbd_hits_south++;
          }
        }
        else if(ipmt >= 64){
          if(q > _mbd_charge_threshold) {
            m_mbd_hits_north++;
          }
        }
      }
    }
  }
  else if(!isMC){
    MbdPmtContainer * mbdpmts =  static_cast<MbdPmtContainer*>(findNode::getClass<MbdPmtContainer>(topNode, "MbdPmtContainer"));
    if(mbdpmts){
      for (int ipmt=0; ipmt < 128; ipmt++){
        Float_t q = mbdpmts->get_pmt(ipmt)->get_q();
        if(ipmt < 64) {
          if(q > _mbd_charge_threshold) {
            m_mbd_hits_south++;
          }
        }
        else if(ipmt >= 64){
          if(q > _mbd_charge_threshold) {
            m_mbd_hits_north++;
          }
        }
      }
    }
  }   
  //if(m_mbd_hits_north ==0 || m_mbd_hits_south ==0) return Fun4AllReturnCodes::ABORTEVENT; 

  m_mbd_mean_time = -999;
  MbdOut * mbdout =  static_cast<MbdOut*>(findNode::getClass<MbdOut>(topNode, "MbdOut"));
  if(!mbdout) return Fun4AllReturnCodes::ABORTRUN;
  m_mbd_mean_time = mbdout->get_t0();// - mbd_t0_corr[m_run_number];
  m_mbd_charge_south = mbdout->get_q(0);
  m_mbd_charge_north = mbdout->get_q(1);
  m_mbd_time_south = mbdout->get_time(0);
  m_mbd_time_north = mbdout->get_time(1);
  
  if(doZDC){
    Zdcinfo* zdcinfo = findNode::getClass<Zdcinfo>( topNode, m_zdcinfo_node_name );
    m_zdc_energy_south= zdcinfo->get_zdc_energy(0);
    m_zdc_energy_north = zdcinfo->get_zdc_energy(1);
  }

  //nClusters=0;
  //RawClusterContainer *clusters = static_cast<RawClusterContainer*>(findNode::getClass<RawClusterContainer>(topNode, "PHOTONCLUSTER"));
  //if(!clusters) return Fun4AllReturnCodes::ABORTRUN;
  //RawClusterContainer::ConstRange begin_end = clusters->getClusters(); 

  if(doMBvar){
    TowerInfoContainer* offlinetowersOH = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT");
    TowerInfoContainer* offlinetowersIH = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN");
    TowerInfoContainer* offlinetowersEM = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC");

    RawTowerGeomContainer *geomIH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
    RawTowerGeomContainer *geomOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
    RawTowerGeomContainer *geomEM = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC");

    totalihcalenergy= 0;
    totalohcalenergy = 0;
    totalemcalenergy = 0;
    totalohcal_et = 0;
    totalihcal_et = 0;
    totalemcal_et = 0;

    int size = offlinetowersOH->size();
    for (int channel = 0; channel < size; channel++) {
      TowerInfo* offlinetower = offlinetowersOH->get_tower_at_channel(channel);
      if (!offlinetower->get_isGood()) continue;
      totalohcalenergy+= offlinetower->get_energy();
      unsigned int calokey = offlinetowersOH->encode_key(channel);
      int ieta = offlinetowersOH->getTowerEtaBin(calokey);
      int iphi = offlinetowersOH->getTowerPhiBin(calokey);
      const RawTowerDefs::keytype key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALOUT, ieta, iphi);
      double r = geomOH->get_tower_geometry(key)->get_center_radius(); 
      double correta = std::asinh(vz/r);
      double et = offlinetower->get_energy() / std::cosh(correta);
      totalohcal_et += et;
    }
    size = offlinetowersIH->size();
    for (int channel = 0; channel < size; channel++) {
      TowerInfo* offlinetower =offlinetowersIH->get_tower_at_channel(channel);
      if (!offlinetower->get_isGood()) continue;
      totalihcalenergy+= offlinetower->get_energy();
      unsigned int calokey = offlinetowersIH->encode_key(channel);
      int ieta = offlinetowersIH->getTowerEtaBin(calokey);
      int iphi = offlinetowersIH->getTowerPhiBin(calokey);
      const RawTowerDefs::keytype key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALIN, ieta, iphi);
      double r = geomIH->get_tower_geometry(key)->get_center_radius(); 
      double correta = std::asinh(vz/r);
      double et = offlinetower->get_energy() / std::cosh(correta);
      totalihcal_et += et;
    }
    size = offlinetowersEM->size();
    for (int channel = 0; channel < size; channel++) {
      TowerInfo* offlinetower = offlinetowersEM->get_tower_at_channel(channel);
      if (!offlinetower->get_isGood()) continue;
      totalemcalenergy += offlinetower->get_energy();
      unsigned int calokey = offlinetowersEM->encode_key(channel);
      int ieta = offlinetowersEM->getTowerEtaBin(calokey);
      int iphi = offlinetowersEM->getTowerPhiBin(calokey);
      const RawTowerDefs::keytype key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::CEMC, ieta, iphi);
      double r = geomEM->get_tower_geometry(key)->get_center_radius(); 
      double correta = std::asinh(vz/r);
      double et = offlinetower->get_energy() / std::cosh(correta);
      totalemcal_et += et;
    }
  }

  //bool pass_leadcluster_cut = true;
  if(doClusters){
    nClustersMother=0;
    RawClusterContainer *clustersmother = static_cast<RawClusterContainer*>(findNode::getClass<RawClusterContainer>(topNode, "PHOTONCLUSTERMOTHER"));
    if(!clustersmother) return Fun4AllReturnCodes::ABORTRUN;
    RawClusterContainer::ConstRange begin_end_mother = clustersmother->getClusters(); 

    float maxclusterpt=-1;
    for(hiter_mother = begin_end_mother.first; hiter_mother != begin_end_mother.second; ++hiter_mother)
    {
      RawCluster* cluster = hiter_mother->second;

      CLHEP::Hep3Vector vertex;
      vertex.set(vx,vy,vz);
      CLHEP::Hep3Vector E_vec_cluster = RawClusterUtility::GetECoreVec(static_cast<const RawCluster&>(*cluster), vertex);
        
      float clPt = E_vec_cluster.perp();
      float clEta = E_vec_cluster.pseudoRapidity();
      float clPhi = E_vec_cluster.phi();
      float clE = E_vec_cluster.mag();
      if(clPt < _emcal_cluster_emincut) continue;
      if(fabs(clEta) > _emcal_cluster_etacut) continue;
      float e11 = cluster->get_shower_shape_parameter("e11");
      float e33 = cluster->get_shower_shape_parameter("e33");
      float e32 = cluster->get_shower_shape_parameter("e32");
      float e35 = cluster->get_shower_shape_parameter("e35");
      cluster_mother_e11e33[nClustersMother] = (e33 >0 ) ? e11/e33 : -1; 
      cluster_mother_e32e35[nClustersMother] = (e35 >0 ) ? e32/e35 : -1; 
      cluster_mother_et1[nClustersMother] = cluster->get_shower_shape_parameter("et1");
      cluster_mother_weta_cogx[nClustersMother] = cluster->get_shower_shape_parameter("weta_cogx");
      cluster_mother_wphi_cogx[nClustersMother] = cluster->get_shower_shape_parameter("wphi_cogx");
      cluster_mother_eta[nClustersMother] = clEta;
      cluster_mother_phi[nClustersMother] = clPhi;
      cluster_mother_e[nClustersMother] = clE;
      cluster_mother_meantime[nClustersMother] = cluster->mean_time();
      cluster_mother_drad[nClustersMother] = cluster->get_shower_shape_parameter("drad");
      cluster_mother_iso03_emcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_03_emcal");
      cluster_mother_iso03_ihcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_03_hcalin");
      cluster_mother_iso03_ohcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_03_hcalout");
      cluster_mother_iso04_emcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_04_emcal");
      cluster_mother_iso04_ihcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_04_hcalin");
      cluster_mother_iso04_ohcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_04_hcalout");
      
      cluster_mother_iso03_sub_emcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_sub_03_emcal");
      cluster_mother_iso03_sub_ihcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_sub_03_hcalin");
      cluster_mother_iso03_sub_ohcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_sub_03_hcalout");
      cluster_mother_iso04_sub_emcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_sub_04_emcal");
      cluster_mother_iso04_sub_ihcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_sub_04_hcalin");
      cluster_mother_iso04_sub_ohcal[nClustersMother] = cluster->get_shower_shape_parameter("iso_sub_04_hcalout");

      cluster_mother_bdt[nClustersMother] = cluster->get_shower_shape_parameter("bdt_score");
      if(clPt > maxclusterpt) maxclusterpt = clPt;
      nClustersMother++;
    }
    //pass_leadcluster_cut = (maxclusterpt >= _emcal_leadcluster_emincut);
  }
  /*
  for(hiter= begin_end.first; hiter!= begin_end.second; ++hiter)
  {
    PhotonClusterv1 *cluster = dynamic_cast<PhotonClusterv1*>(hiter->second);

    CLHEP::Hep3Vector vertex;
    vertex.set(vx,vy,vz);
    CLHEP::Hep3Vector E_vec_cluster = RawClusterUtility::GetECoreVec(static_cast<const RawCluster&>(*cluster), vertex);

    float clPt = E_vec_cluster.perp();
    float clEta = E_vec_cluster.pseudoRapidity();
    float clPhi = E_vec_cluster.phi();
    float clE = E_vec_cluster.mag();
    if(clPt < _emcal_cluster_emincut) continue;
    if(fabs(clEta) > _emcal_cluster_etacut) continue;

    float e11 = cluster->get_shower_shape_parameter("e11");
    float e33 = cluster->get_shower_shape_parameter("e33");
    float e32 = cluster->get_shower_shape_parameter("e32");
    float e35 = cluster->get_shower_shape_parameter("e35");
    cluster_e11e33[nClusters] = (e33 >0 ) ? e11/e33 : -1; 
    cluster_e32e35[nClusters] = (e35 >0 ) ? e32/e35 : -1; 
    cluster_et1[nClusters] = cluster->get_shower_shape_parameter("et1");
    cluster_weta_cogx[nClusters] = cluster->get_shower_shape_parameter("weta_cogx");
    cluster_wphi_cogx[nClusters] = cluster->get_shower_shape_parameter("wphi_cogx");
    cluster_eta[nClusters] = clEta;
    cluster_phi[nClusters] = clPhi;
    cluster_e[nClusters] = clE;
    cluster_meantime[nClusters] = cluster->mean_time();
    cluster_drad[nClusters] = cluster->get_shower_shape_parameter("drad");
    cluster_iso03_emcal[nClusters] = cluster->get_shower_shape_parameter("iso_03_emcal");
    cluster_iso03_ihcal[nClusters] = cluster->get_shower_shape_parameter("iso_03_hcalin");
    cluster_iso03_ohcal[nClusters] = cluster->get_shower_shape_parameter("iso_03_hcalout");
    cluster_iso04_emcal[nClusters] = cluster->get_shower_shape_parameter("iso_04_emcal");
    cluster_iso04_ihcal[nClusters] = cluster->get_shower_shape_parameter("iso_04_hcalin");
    cluster_iso04_ohcal[nClusters] = cluster->get_shower_shape_parameter("iso_04_hcalout");

    if(_enablemesoninfo){
      TLorentzVector photon1;
      photon1.SetPtEtaPhiE(clPt,clEta,clPhi,clE);

      nPairs=0;
      short idx1 = nClusters;
      short idx2 = 0;
      short photonidx2=0;
      for(hiter2 = begin_end.first; hiter2 != begin_end.second; hiter2++)
      {
        idx2++;
        if(idx2 -1 <= idx1) continue;
        if(hiter == hiter2) continue;
        PhotonClusterv1 *cluster2 = dynamic_cast<PhotonClusterv1*>(hiter2->second);
        CLHEP::Hep3Vector E_vec_cluster2 = RawClusterUtility::GetECoreVec(static_cast<const RawCluster&>(*cluster2), vertex);
        float clPt2 = E_vec_cluster2.perp();
        float clEta2 = E_vec_cluster2.pseudoRapidity();
        float clPhi2 = E_vec_cluster2.phi();
        float clE2 = E_vec_cluster2.mag();

        if(clPt2 < _emcal_cluster_emincut) continue;
        if(fabs(clEta2) > _emcal_cluster_etacut) continue;
        photonidx2++;
        TLorentzVector photon2;
        photon2.SetPtEtaPhiE(clPt2, clEta2, clPhi2, clE2);

        TLorentzVector photon = photon1+photon2;
        if(photon.M() < dimasslow || photon.M() > dimasshigh) continue;
        diphoton_e[nPairs] = photon.E();
        diphoton_m[nPairs] = photon.M();
        diphoton_eta[nPairs] = photon.Eta();
        diphoton_phi[nPairs] = photon.Phi();
        diphoton_e1[nPairs] = photon1.E();
        diphoton_e2[nPairs] = photon2.E();
        diphoton_eta1[nPairs] = photon1.Eta();
        diphoton_eta2[nPairs] = photon2.Eta();
        diphoton_phi1[nPairs] = photon1.Phi();
        diphoton_phi2[nPairs] = photon2.Phi();
        diphoton_idx1[nPairs] = idx1;
        diphoton_idx2[nPairs] = idx1 + photonidx2;
        nPairs++;
      }
    }
    nClusters++;
  }

  if(_enablemesoninfo && nPairs==0) return Fun4AllReturnCodes::ABORTEVENT;
*/

  if(doJets){
    JetContainer* Jets = static_cast<JetContainer*>(findNode::getClass<JetContainer>(topNode, jetnodenameunsub));
    JetContainer* JetsCalib = static_cast<JetContainer*>(findNode::getClass<JetContainer>(topNode, jetnodenameunsubcalib));
    JetContainer* JetsSub = findNode::getClass<JetContainer>(topNode, jetnodenamesub);
    JetContainer* JetsSubCalib = findNode::getClass<JetContainer>(topNode, jetnodenamesubcalib);
    if(!Jets || !JetsCalib || !JetsSub || !JetsSubCalib)
    {
      std::cout << "CaloAna::process_towers - Error can not find jet node : " << jetnodenameunsub.c_str() << " / " << jetnodenameunsubcalib.c_str() << " / " << jetnodenamesub.c_str() << " / " << jetnodenamesubcalib.c_str() << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    TowerInfoContainer *towersEM = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC_RETOWER");
    TowerInfoContainer *towersIH = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN");
    TowerInfoContainer *towersOH = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT"); 
    if(!towersEM || !towersIH || !towersOH)
    {
      std::cout <<"CaloAna::process_towers - Error can not find tower node " << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    TowerInfoContainer *towersEMSub = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC_RETOWER_SUB1");
    TowerInfoContainer *towersIHSub = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN_SUB1");
    TowerInfoContainer *towersOHSub = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT_SUB1"); 

    // get tower geometry
    RawTowerGeomContainer *geomIH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
    RawTowerGeomContainer *geomOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
    if(!geomIH || !geomOH)
    {
      std::cout <<"CaloAna::process_towers - Error can not find tower geometry node " << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    std::map<int, float> index_jet_calib;
    std::map<int, float> index_jet_sub_calib;
    int index_counter=0;
    for (auto _calibjet : *JetsCalib) {
      index_jet_calib[index_counter] = _calibjet->get_pt();
      index_counter++;
    }
    index_counter=0;
    for (auto _subcalibjet : *JetsSubCalib) {
      index_jet_sub_calib[index_counter] = _subcalibjet->get_pt();
      index_counter++;
    }

    float maxjetpt = -1;
    nJets=0;
    index_counter=0;
    for (auto jet : *Jets)
    {    
      index_counter++;
      if(jet->get_pt() < _jet_minetcut) continue;
      if(!(fabs(jet->get_eta()) < _jet_etacut)) continue;

      jet_e[nJets] = jet->get_e();
      jet_pt[nJets] = jet->get_pt();
      jet_eta[nJets] = jet->get_eta();
      jet_phi[nJets] = jet->get_phi();
      jet_meantime[nJets] = jet->get_property(Jet::PROPERTY::prop_t);
      maxjetpt = std::max(maxjetpt, jet_pt[nJets]);
      jet_calib_pt[nJets] = index_jet_calib[index_counter-1];

   //   std::cout << "jet pt vs jet pt calib : " << jet_pt[nJets] << " / " << jet_calib_pt[nJets] << std::endl;
      
      m_jetfrac_emcal[nJets] = 0;
      m_jetfrac_ihcal[nJets] = 0;
      m_jetfrac_ohcal[nJets] = 0;

      for (auto comp: jet->get_comp_vec())
      {
        unsigned int channel = comp.second;
        TowerInfo *tower;

        if(comp.first == 26 || comp.first == 30)
        { // IHcal 

          tower = towersIH->get_tower_at_channel(channel);
          if(!tower || !geomIH){ continue; }
          if(!tower->get_isGood()) continue;
          float tower_e = tower->get_energy();

          m_jetfrac_ihcal[nJets]+= tower_e;
        }
        else if(comp.first == 27 || comp.first == 31)
        { // OHcal 

          tower = towersOH->get_tower_at_channel(channel);

          if(!tower || !geomOH){ continue; }
          if(!tower->get_isGood()) continue;

          float tower_e = tower->get_energy();
          m_jetfrac_ohcal[nJets] += tower_e;
        }
        else if(comp.first == 28 || comp.first == 29)
        { // EMCal (retowered)

          tower = towersEM->get_tower_at_channel(channel);

          if(!tower || !geomIH){ continue; }
          if(!tower->get_isGood()) continue;
          float tower_e = tower->get_energy();

          m_jetfrac_emcal[nJets] += tower_e;
        }
      }

      if(!std::isfinite(jet_e[nJets])){std::cout << "Invalid energy of jets... something very wrong...!! checkout!!!" << std::endl;}
      if(jet_e[nJets] > 0){
        m_jetfrac_ihcal[nJets] /= jet_e[nJets];
        m_jetfrac_ohcal[nJets] /= jet_e[nJets];
        m_jetfrac_emcal[nJets] /= jet_e[nJets];
      }
      else{
        m_jetfrac_emcal[nJets] = 0;
        m_jetfrac_ihcal[nJets] = 0;
        m_jetfrac_ohcal[nJets] = 0;
      }
      nJets++;
    }

    //bool pass_leadjet_cut = (maxjetpt >= _jet_leadminetcut);

    //if(!isMC && (!pass_leadcluster_cut && !pass_leadjet_cut)) return Fun4AllReturnCodes::ABORTEVENT;

    
    TowerBackground *bkg = findNode::getClass<TowerBackground>(topNode, "TowerInfoBackground_Sub2");
    const std::vector<float> &UE_EM = bkg->get_UE(0);
    const std::vector<float> &UE_IH = bkg->get_UE(1);
    const std::vector<float> &UE_OH = bkg->get_UE(2);

    nJetsSub=0;
    index_counter=0;
    isdijet=false;
    float leadingjete=-1;
    float subleadingjete=-1;
    float leadingjetphi = -999;
    float subleadingjetphi = -999;

    for (auto jet : *JetsSub)
    {    
      index_counter++;
      if(jet->get_e()<0)continue;
      if(leadingjete < jet->get_e()){
        subleadingjete = leadingjete;
        subleadingjetphi = leadingjetphi;
        leadingjete =  jet->get_e();
        leadingjetphi = jet->get_phi();
      }
      else if(leadingjete > jet->get_e() && jet->get_e() > subleadingjete){
        subleadingjete = jet->get_e();
        subleadingjetphi =jet->get_phi();
      }

      if(jet->get_pt() < _jet_minetcut) continue;
      if(!(fabs(jet->get_eta()) < _jet_etacut)) continue;

      jet_sub_e[nJetsSub] = jet->get_e();
      jet_sub_pt[nJetsSub] = jet->get_pt();
      jet_sub_eta[nJetsSub] = jet->get_eta();
      jet_sub_phi[nJetsSub] = jet->get_phi();
      jet_sub_meantime[nJetsSub] = jet->get_property(Jet::PROPERTY::prop_t);
      jet_sub_calib_pt[nJetsSub] = index_jet_sub_calib[index_counter-1];

      float ue_em = 0;
      float ue_ih = 0;
      float ue_oh = 0;

      m_jet_subfrac_emcal[nJetsSub] = 0;
      m_jet_subfrac_ihcal[nJetsSub] = 0;
      m_jet_subfrac_ohcal[nJetsSub] = 0;

      for (auto comp: jet->get_comp_vec())
      {
        unsigned int channel = comp.second;
        TowerInfo *tower;

        if(comp.first == 26 || comp.first == 30)
        { // IHcal 

          tower = towersIHSub->get_tower_at_channel(channel);
          if(!tower || !geomIH){ continue; }
          if(!tower->get_isGood()) continue;

          unsigned int calokey = towersIHSub->encode_key(channel);
          int ieta = towersIHSub->getTowerEtaBin(calokey);
          float tower_e = tower->get_energy();

          m_jet_subfrac_ihcal[nJetsSub]+= tower_e;
          ue_ih += UE_IH[ieta];
        }
        else if(comp.first == 27 || comp.first == 31)
        { // OHcal 

          tower = towersOHSub->get_tower_at_channel(channel);

          if(!tower || !geomOH){ continue; }
          if(!tower->get_isGood()) continue;

          unsigned int calokey = towersOHSub->encode_key(channel);
          int ieta = towersOHSub->getTowerEtaBin(calokey);
          float tower_e = tower->get_energy();
          m_jet_subfrac_ohcal[nJetsSub] += tower_e;
          ue_oh += UE_OH[ieta];
        }
        else if(comp.first == 28 || comp.first == 29)
        { // EMCal (retowered)

          tower = towersEMSub->get_tower_at_channel(channel);

          if(!tower || !geomIH){ continue; }
          if(!tower->get_isGood()) continue;

          unsigned int calokey = towersEMSub->encode_key(channel);
          int ieta = towersEMSub->getTowerEtaBin(calokey);
          float tower_e = tower->get_energy();

          m_jet_subfrac_emcal[nJetsSub] += tower_e;
          ue_em += UE_EM[ieta];
        }
      }

      if(!std::isfinite(jet_sub_e[nJetsSub])){std::cout << "Invalid energy of jets... something very wrong...!! checkout!!!" << std::endl;}
      if(jet_sub_e[nJetsSub]>0){
        m_jet_subfrac_ihcal[nJetsSub] /= jet_sub_e[nJetsSub];
        m_jet_subfrac_ohcal[nJetsSub] /= jet_sub_e[nJetsSub];
        m_jet_subfrac_emcal[nJetsSub] /= jet_sub_e[nJetsSub];
      }
      else{
        m_jet_subfrac_emcal[nJetsSub] = 0;
        m_jet_subfrac_ihcal[nJetsSub] = 0;
        m_jet_subfrac_ohcal[nJetsSub] = 0;
      }
      
      jet_sub_UE_emcal[nJetsSub] = ue_em;
      jet_sub_UE_ihcal[nJetsSub] = ue_ih;
      jet_sub_UE_ohcal[nJetsSub] = ue_oh;

      if(m_jet_subfrac_emcal[nJetsSub] < -990) {
        std::cout << "something is very very wrong... abort!!! " << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
      nJetsSub++;
    }


    float dphi = std::abs(subleadingjetphi - leadingjetphi);
    if(dphi > M_PI) dphi = 2*M_PI - dphi;
    float xj = subleadingjete/leadingjete;
    if(dphi > 3*M_PI/4 && xj > 0.2) isdijet =true;
    
    if(isMC){
      JetContainer *TruthJets = findNode::getClass<JetContainer>(topNode, "AntiKt_Truth_r04");
      if(TruthJets)
      {
        nTruthJets=0;
        for (auto truthjet : *TruthJets)
        {
          if(truthjet->get_pt() < _truthjet_minetcut) continue;
          truth_jet_e[nTruthJets] = truthjet->get_e();
          truth_jet_pt[nTruthJets] = truthjet->get_pt();
          truth_jet_eta[nTruthJets] = truthjet->get_eta();
          truth_jet_phi[nTruthJets] = truthjet->get_phi();
          nTruthJets++;
        }
      }
    }
  }


  if(!isMC)
  { 
    if(!doMBEventsOnly){
      if(doJets){
        if(ScaledTriggerBit[22] ==0 && ScaledTriggerBit[18]==0) return Fun4AllReturnCodes::ABORTEVENT;
        if(nJetsSub==0) return Fun4AllReturnCodes::ABORTEVENT;
      }
      else if(!doJets){
        if(doMBvar && ScaledTriggerBit[12] ==0 && ScaledTriggerBit[14]==0) return Fun4AllReturnCodes::ABORTEVENT;
      }
    }
    else if(doMBEventsOnly){
      if(ScaledTriggerBit[12] ==0 && ScaledTriggerBit[14]==0) return Fun4AllReturnCodes::ABORTEVENT;
    }
  }
  towerntuple->Fill();

  return Fun4AllReturnCodes::EVENT_OK;
}
  

int CaloAna::ProcessGlobalEventInfo(PHCompositeNode* topNode){

  vz=-999;
  vx=-999;
  vy=-999;
    
  bool isglbvtx=true;
/*
  MbdVertexMap *mbdvtxmap = findNode::getClass<MbdVertexMap>(topNode,"MbdVertexMap");
  if(!mbdvtxmap || mbdvtxmap->empty()){ 
    isglbvtx=false;
  }
  if(isglbvtx){
    MbdVertex *bvertex= nullptr;
    if (mbdvtxmap)
    {
      for (MbdVertexMap::ConstIter mbditer= mbdvtxmap->begin(); mbditer != mbdvtxmap->end(); ++mbditer)
      {
        bvertex = mbditer->second;
      }
      if(!bvertex){std::cout << "could not find globalvtxmap iter :: set vtx to (-999,-999,-999)" << std::endl;}
      else if(bvertex){
        m_vertex = bvertex->get_z();
      }
    }
  }
*/

  GlobalVertexMap *globalvtxmap = findNode::getClass<GlobalVertexMap>(topNode,"GlobalVertexMap");
  if(!globalvtxmap){
    std::cout << " no node.." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if(globalvtxmap->empty()){ 
    isglbvtx=false;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  if(isglbvtx){
    std::vector<GlobalVertex*> vertices = globalvtxmap->get_gvtxs_with_type(m_vertex_type_sel);
    if(!vertices.empty())
    {
      if(vertices.at(0))
      {
        vx= vertices.at(0)->get_x();
        vy= vertices.at(0)->get_y();
        vz= vertices.at(0)->get_z();
      }
      if(vertices.size() >1)
      {
        //std::cout << "More than one vertex of selected type!" << std::endl;
      }
    }
  }

  Gl1Packet *gl1_packet = findNode::getClass<Gl1Packet>(topNode, "14001");
  if (gl1_packet)
  {
    uint64_t gl1_scaledtriggervector = gl1_packet->lValue(0, "ScaledVector");
    uint64_t gl1_livetriggervector = gl1_packet->lValue(0, "TriggerVector");

    for (int i = 0; i < 64; i++)
    {
      ScaledTriggerBit[i] = ((gl1_scaledtriggervector & 0x1U) == 0x1U);
      LiveTriggerBit[i] = ((gl1_livetriggervector & 0x1U) == 0x1U);
      gl1_scaledtriggervector = (gl1_scaledtriggervector >> 1U) & 0xffffffffU;
      gl1_livetriggervector = (gl1_livetriggervector >> 1U) & 0xffffffffU;
    }
  }

  if(isMC){
    EventHeader *event_header = findNode::getClass<EventHeader>(topNode, "EventHeader");
    if(!event_header) return Fun4AllReturnCodes::ABORTRUN;
    npart = event_header->get_intval("npart");
    ncoll = event_header->get_intval("ncoll");
    bimp = event_header->get_floatval("bimp");
    truth_vz = -999, truth_vx = -999, truth_vy = -999;
    PHG4TruthInfoContainer *truthinfo = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
    if (truthinfo)
    {
      PHG4VtxPoint *gvertex = truthinfo->GetPrimaryVtx(truthinfo->GetPrimaryVertexIndex());
      if(!gvertex)
      {
        return Fun4AllReturnCodes::ABORTEVENT;
      }
      
      truth_vz = gvertex->get_z();
      truth_vx = gvertex->get_x();
      truth_vy = gvertex->get_y();
    }
  }
      
  isMinBias=false;
  centbin=-999;
  CentralityInfo *centrality = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo");    
  if (centrality)
  {   
    float centile = (centrality->has_centile(CentralityInfo::PROP::mbd_NS) ? centrality->get_centile(CentralityInfo::PROP::mbd_NS) : -999.99);
    centbin = centile*100;
    isMinBias = false;//minimumbiasinfo->isAuAuMinimumBias(); 
  }   

/*  MinimumBiasInfo *minimumbiasinfo = findNode::getClass<MinimumBiasInfo>(topNode, "MinimumBiasInfo");
  if (!minimumbiasinfo)
  {   
    std::cout << "no minimumbias node " << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }  
*/
  //if(!isMinBias) return Fun4AllReturnCodes::ABORTEVENT;

  return Fun4AllReturnCodes::EVENT_OK;
}

void CaloAna::ProcessFillSumEtTruth(PHCompositeNode* topNode){
    truth_sumet = 0;
    PHG4TruthInfoContainer *truthinfo = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
    if (!truthinfo){
      std::cout << PHWHERE << "PHG4TruthInfoContainer node is missing.. something is wrong abort!"<< std::endl;
      return;
    }
    PHG4TruthInfoContainer::Range range = truthinfo->GetPrimaryParticleRange();
    for (PHG4TruthInfoContainer::ConstIterator iter = range.first; iter != range.second; ++iter) {
      float pmass = 0.938272;
      // Get truth particle
      const PHG4Particle *truth = iter->second;
      if (!truth) {
        std::cout << "missing particle" << std::endl;
        continue;
      }
      if (!truthinfo->is_primary(truth)) continue;
      if (truthinfo->isEmbeded(truth->get_track_id()) != 0) continue;

      int abs_pid = std::abs(truth->get_pid());
      if (abs_pid == 12 || abs_pid == 14 || abs_pid == 16 || abs_pid == 13) continue;

      /// Get this particles momentum, etc.
      float truth_pt = sqrt(truth->get_px() * truth->get_px() + truth->get_py() * truth->get_py());
      float truth_pz = truth->get_pz();
      float psquare = truth_pt * truth_pt + truth_pz*truth_pz;
      float p = std::sqrt(psquare);
      float truthpar_eta = calc_eta(p, truth_pz);
      if(std::abs(truthpar_eta) > 1.1) continue;

      std::vector<int>::iterator parit = find(baryons.begin(), baryons.end(), truth->get_pid());
      std::vector<int>::iterator apart = find(baryons.begin(), baryons.end(), -truth->get_pid());
      float truthpar_e = -1;
      if(parit != baryons.end())
      {
          truthpar_e = truth->get_e() - sqrt(truth->get_e()*truth->get_e()-psquare);
      }
      else if(apart != baryons.end())
      {
          truthpar_e = truth->get_e() - sqrt(truth->get_e()*truth->get_e()-psquare) + pmass*2;
      }
      else
      {
        truthpar_e = truth->get_e();
      }
      float truth_et = truthpar_e / std::cosh(truthpar_eta);
      truth_sumet += truth_et;
    }
}

void CaloAna::ProcessFillTruthMesonParticle(PHCompositeNode* topNode, float truthvz){
  TruthNeutralMesonContainer* truthcont = findNode::getClass<TruthNeutralMesonContainer>(topNode,"TruthNeutralMeson");
  if (!truthcont)
  {
    std::cout << PHWHERE << " missing TruthNeutralMesonContainer node " << std::endl;
    return;
  }

  float etamin = GetShiftedEta(truthvz,-2);
  float etamax = GetShiftedEta(truthvz,2);
  truthpar_n=0;
  TruthNeutralMesonContainer::Range range = truthcont->getMesons();
  for(TruthNeutralMesonContainer::ConstIterator it = range.first; it != range.second; ++it)
  {
    TruthNeutralMeson* truth = it->second;
    if(!truth)
    {
      std::cout << "no truthneutralmeson continuing" << std::endl;
      continue;
    }

    int _pid = truth->get_pid();
    if(_pid != 111 && _pid != 221) continue;
    float _e = truth->get_e();
    float _pt = truth->get_pt();
    float _eta = truth->get_eta();
    float _phi = truth->get_phi();

    bool _isdiphoton = truth->is_diphoton();

    TLorentzVector t;
    t.SetPtEtaPhiE(_pt, _eta, _phi, _e);
    if(t.Eta() > etamax || t.Eta() < etamin) continue;

    truth_id[truthpar_n] = _pid;
    truth_e[truthpar_n] = t.E();
    truth_eta[truthpar_n] = t.Eta();
    truth_phi[truthpar_n] = t.Phi();
    found_diphotondecay[truthpar_n] = truth->is_diphoton();
    found_3pi0decay[truthpar_n] = truth->is_eta_3pi0();
    found_pi0pipmdecay[truthpar_n] = truth->is_eta_pi0pipm();
    isconverted1[truthpar_n]= false;
    isconverted2[truthpar_n]= false;
    truth_e1[truthpar_n] = -1;
    truth_eta1[truthpar_n] = -999;
    truth_phi1[truthpar_n] = -999;
    truth_e2[truthpar_n] = -1;
    truth_eta2[truthpar_n] = -999;
    truth_phi2[truthpar_n] = -999;
    if(_isdiphoton)
    {
      for(int i=0; i<2; ++i){
        float _decaye = truth->get_photon_e(i);
        float _decayeta = truth->get_photon_eta(i);
        float _decayphi = truth->get_photon_phi(i);

        if(i ==0){
          truth_e1[truthpar_n] = _decaye;
          truth_eta1[truthpar_n] = _decayeta;
          truth_phi1[truthpar_n] = _decayphi;
          isconverted1[truthpar_n]= truth->get_photon_converted(i);
        }
        else if(i==1){
          truth_e2[truthpar_n] = _decaye;
          truth_eta2[truthpar_n] = _decayeta;
          truth_phi2[truthpar_n] = _decayphi;
          isconverted2[truthpar_n] = truth->get_photon_converted(i);
        }
      }
    }
    isconverted[truthpar_n]= isconverted1[truthpar_n] && isconverted2[truthpar_n];
    truthpar_n++;
  }
}

void CaloAna::ProcessFillTruthPhotonParticle(float truthvz){

  m_hepmc_by_barcode.clear();
  m_g4_by_id.clear();
  m_g4_by_barcode.clear();
  m_seen_barcodes.clear();

  float etamin = GetShiftedEta(truthvz,-2);
  float etamax = GetShiftedEta(truthvz,2);
  for(auto &ev : *m_genevtmap){
    PHHepMCGenEvent* evt = ev.second;
    if(!evt || !evt->getEvent()) continue;

    HepMC::GenEvent* h = evt->getEvent();
    for(auto it=h->particles_begin(); it!=h->particles_end(); ++it){
      HepMC::GenParticle* p = *it;
      m_hepmc_by_barcode[p->barcode()] = p;
    }
  }

  truthpar_n=0;
  PHG4TruthInfoContainer::ConstRange range = m_truthinfo->GetParticleRange();
  for(auto it=range.first; it!=range.second; ++it){
    PHG4Particle* p = it->second;
    m_g4_by_id[p->get_track_id()] = p;
    m_g4_by_barcode[p->get_barcode()] = p;
  }

  for(auto it=range.first; it!=range.second; ++it){
    PHG4Particle* g4p = it->second;
    if(!g4p) continue;
    if(g4p->get_pid() != 22) continue;

    int bc = g4p->get_barcode();
    if(m_seen_barcodes.count(bc)) continue;
    m_seen_barcodes.insert(bc);

    PHG4Particle* top_g4 = g4_to_top(g4p);
    if(!top_g4) continue; 

    int hepmc_bc = top_g4->get_barcode();
    HepMC::GenParticle* hep = get_hepmc_particle(hepmc_bc);

    if(!hep) continue;

    int root_pdg = find_hepmc_pdg(hep);
    if(is_hadron(root_pdg)) continue;

    float px = g4p->get_px();
    float py = g4p->get_py();
    float pz = g4p->get_pz();
    float e = g4p->get_e();

    float phi = std::atan2(py,px);
    float p = std::sqrt(px*px+py*py+pz*pz);
    float eta = calc_eta(p, pz);
    if(eta > etamax || eta < etamin) continue;
    truth_id[truthpar_n] = g4p->get_pid();
    truth_e[truthpar_n] = e;
    truth_eta[truthpar_n] = eta;
    truth_phi[truthpar_n] = phi;
    truthpar_n++;
  }
}


PHG4Particle* CaloAna::g4_to_top(PHG4Particle* p)
{
  PHG4Particle* cur = p;
  while(cur){
    int parid = cur->get_parent_id();
    if(parid <= 0) return cur; 

    auto it = m_g4_by_id.find(parid);
    if(it == m_g4_by_id.end()) return cur;

    PHG4Particle* parent = it->second;
    if(is_hadron(parent->get_pid())) return nullptr; 
    cur = parent;
  }
  return nullptr;
}

HepMC::GenParticle* CaloAna::get_hepmc_particle(int barcode)
{
  auto it = m_hepmc_by_barcode.find(barcode);
  if(it == m_hepmc_by_barcode.end()) return nullptr;
  return it->second;
}

int CaloAna::find_hepmc_pdg(HepMC::GenParticle* p)
{
  if(!p) return 0;

  HepMC::GenParticle* cur = p;

  while(true){
    HepMC::GenVertex* vtx = cur->production_vertex();
    if(!vtx) break;

    if(vtx->particles_in_const_begin() == vtx->particles_in_const_end())
      break;

    HepMC::GenParticle* parent = *(vtx->particles_in_const_begin());
    if(!parent) break;

    if(is_hadron(parent->pdg_id())) return parent->pdg_id();

    cur = parent;
  }

  return cur->pdg_id();
}


Double_t CaloAna::GetShiftedEta(float _vz, float _eta)
{
  double radius = 93;
  double theta = 2*atan(exp(-_eta));
  double z = radius / tan(theta);
  double zshifted = z - _vz;
  double thetashifted = atan2(radius,zshifted);
  double etashifted = -log(tan(thetashifted/2.0));
  return etashifted;
}

int CaloAna::End(PHCompositeNode* /*topNode*/)
{
  outfile->cd();
  towerntuple->Write();
  outfile->Close();
  std::cout << "end..! " << std::endl;
  return 0;
}
