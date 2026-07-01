#ifndef CALOANA_H__
#define CALOANA_H__

// Utility
#include <utility>
#include <vector>
#include <fstream>
#include <TMath.h>
#include <TFile.h>
#include <TNtuple.h>
#include <TTree.h>
#include <TH2.h>
#include <TGraph2D.h>
#include <TF2.h>
#include <cassert>
#include <sstream>
#include <string>
#include <TLorentzVector.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_rng.h>  // for gsl_rng_uniform_pos

// Fun4All
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllHistoManager.h>
#include <fun4all/Fun4AllReturnCodes.h>

// Event
#include <Event/Event.h>
#include <Event/packet.h>
#include <ffaobjects/EventHeaderv1.h>

//Trigger
#include <calotrigger/TriggerRunInfov1.h>
#include <calotrigger/TriggerAnalyzer.h>
#include <calotrigger/LL1Out.h>
#include <calotrigger/LL1Outv1.h>
#include <calotrigger/TriggerPrimitive.h>
#include <calotrigger/TriggerPrimitivev1.h>
#include <calotrigger/TriggerPrimitiveContainer.h>
#include <calotrigger/TriggerPrimitiveContainerv1.h>
#include <calotrigger/TriggerDefs.h>

// Jet base
#include <jetbase/Jet.h>
#include <jetbase/Jetv1.h>
#include <jetbase/JetAlgo.h>
#include <jetbase/JetMap.h>
#include <jetbase/JetContainer.h>
#include <jetbackground/TowerBackgroundv1.h>

// Global vertex
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/GlobalVertexMapv1.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMapv1.h>
#include <globalvertex/GlobalVertex.h>

// G4
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4VtxPoint.h>
#include <g4main/PHG4Shower.h>
#include <g4main/PHG4TruthInfoContainer.h>

// G4Cells includes
#include <g4detectors/PHG4Cell.h>
#include <g4detectors/PHG4CellContainer.h>

// Tower includes
#include <calobase/RawTower.h>
#include <calobase/RawTowerContainer.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/RawTowerGeomContainerv1.h>
#include <calobase/RawTowerGeomContainer_Cylinderv1.h>
#include <calobase/TowerInfoContainerv1.h>
#include <calobase/TowerInfov1.h>
#include <calobase/TowerInfoContainerSimv1.h>
#include <calobase/TowerInfoSimv1.h>
#include <calobase/TowerInfoContainerv2.h>
#include <calobase/TowerInfov2.h>
#include <calobase/TowerInfoContainerv3.h>
#include <calobase/TowerInfov3.h>
#include <calobase/TowerInfoContainerv4.h>
#include <calobase/TowerInfov4.h>
#include <calobase/TowerInfoDefs.h>
#include <calobase/PhotonClusterv1.h>

// MBD
#include <mbd/MbdOut.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtContainerV1.h>
#include <mbd/MbdPmtSimContainerV1.h>
#include <mbd/MbdPmtHit.h>
#include <mbd/MbdGeom.h>

// ZDC
#include <zdcinfo/Zdcinfov2.h>

// Cluster includes
#include <calobase/RawCluster.h>
#include <calobase/RawClusterv1.h>
#include <calobase/RawClusterContainer.h>
#include <calobase/RawClusterUtility.h>
#include <clusteriso/ClusterIso.h>

// phool
#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>

// truth clusters
#include <truthneutralmesonfinder/TruthNeutralMeson.h>
#include <truthneutralmesonfinder/TruthNeutralMesonv1.h>
#include <truthneutralmesonfinder/TruthNeutralMesonContainer.h>


#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#include <HepMC/GenEvent.h>
#include <HepMC/GenVertex.h>
#pragma GCC diagnostic pop

//#include <HepMC/GenVertex.h>             // for GenVertex, GenVertex::partic...
//#include <HepMC/GenParticle.h>           // for GenParticle
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>

// Centrality MB
#include <centrality/CentralityInfo.h>
#include <calotrigger/MinimumBiasInfo.h>
#include <centrality/CentralityInfov1.h>

#include <ffarawobjects/Gl1Packet.h>

// Forward declarations
class Fun4AllHistoManager;
class PHCompositeNode;
class TFile;
class TNtuple;
class TTree;
class TH2F;
class TH1;
class Gl1Packet;
class PHG4Shower;
class TriggerPrimitive;
class TriggerPrimitiveContainer;
class LL1Out;
class TruthNeutralMeson;

class CaloAna : public SubsysReco
{
 public:
  //! constructor
  CaloAna(const std::string &name = "CaloAna",  const char* outname="DST-00021615-0000.root", bool _isMC=false);

  //! destructor
  virtual ~CaloAna();

  //! full initialization
  int Init(PHCompositeNode *);
  void InitOutputFile();
  void InitTree();
  
  //! event processing method
  int process_event(PHCompositeNode *);
  int ProcessGlobalEventInfo(PHCompositeNode *);
  void ProcessFillTruthMesonParticle(PHCompositeNode *, float truthvz);
  void ProcessFillTruthPhotonParticle(float truthvz);
  void ProcessFillSumEtTruth(PHCompositeNode *);

  //! end of run method
  int End(PHCompositeNode *);

  Double_t GetShiftedEta(float _vz, float _eta);

  int process_g4hits(PHCompositeNode *);
  int process_g4cells(PHCompositeNode *);
  int process_towers(PHCompositeNode *);
  int process_clusters(PHCompositeNode *);
  bool FindConversion(PHG4TruthInfoContainer *, int trackid, float energy);
  int Getpeaktime(TH1 *h);
  PHG4Particle* g4_to_top(PHG4Particle* p);
  bool is_hadron(int pdg){return (std::abs(pdg) >= 23); }
  HepMC::GenParticle* get_hepmc_particle(int barcode);
  int find_hepmc_pdg(HepMC::GenParticle* p);
  bool is_g4_hadron(PHG4Particle* p);


  void SetMbdZVtxCut(float _zvtxcut)
  {
    if(_zvtxcut<=0) IsVtxCut = false;
    else IsVtxCut = true;
    vzcut = _zvtxcut;
  };

  void SetPdgId(int _pdgid)
  {
    PDGPID = _pdgid;
  };

  void SetMCFlags(bool _isPythia, bool _isSingleGun)
  {
    isPythia = _isPythia;
    isSingleGun = _isSingleGun;
    if(_isSingleGun) UseClusterTruthVertex = true;
  };
  
  void SetClusterVertexToZero(bool _isSetVtxZero)
  {
    UseClusterVertexZero = _isSetVtxZero;
  }

  void SetUseOfClusters(bool _doClusters)
  {
    doClusters = _doClusters;
  }

  void SetUseOfMBVar(bool _doMBvar)
  {
    doMBvar = _doMBvar;
  }

  void SetUseMBEventsOnly(bool _doMBEventsOnly)
  {
    doMBEventsOnly = _doMBEventsOnly;
  }

  void SetUseOfJets(bool _doJets)
  {
    doJets = _doJets;
  }

  void SetUseOfZDC(bool _doZDC)
  {
    doZDC = _doZDC;
  }

  void SetRunNumber(int RunNumber)
  {
    m_run_number = RunNumber;
  };

  void SetScaledowns(int scaledowns[])
  {
    for(int i=0; i<64;i++){
      m_scaledowns[i] = scaledowns[i];
      std::cout << "prescale set " << i << " : " << m_scaledowns[i] << std::endl;
    }
  };

  void SetTriggerEmulator(bool _useEmulator)
  {
    useEmulator = _useEmulator;
  };

  void SetClusterMinPtCut(float minpt)
  {
    _emcal_cluster_emincut = minpt;
  }

  void SetJetRecoMinPtCut(float minpt)
  {
    _jet_minetcut = minpt;
  }

  void SetJetTruthMinPtCut(float minpt)
  {
    _truthjet_minetcut = minpt;
  }

  void SetJetRecoUnsubLeadingPtCut(float minpt)
  {
    _jet_leadminetcut = minpt;
  }

  void EnablePhotonInfo(bool photonOn)
  {
    _directphotoninfo = photonOn;
  }

  void EnableMesonInfo(bool mesonOn)
  {
    _enablemesoninfo = mesonOn;
  }
    
  float calc_eta(float p, float pz){
      float d=p-std::fabs(pz);
      if(p<=0||d<=0) return (pz<0 ? -999 : 999);
      float n=p+std::fabs(pz);
      float e=0.5*std::log(n/d);
      return (pz<0 ? -e : e);
    }

  void Detector(const std::string &name) { detector = name; }
  void ProcessClearBranchVar();

 protected:
  std::string detector;
  std::string outfilename;
  Fun4AllHistoManager *hm = nullptr;
  TFile *outfile = nullptr;
  TTree *towerntuple = nullptr;
  TH1D * profilehist;
  TH1D * histlumicount;
  Long64_t mbdlivecount=0;
  std::vector<GlobalVertex::VTXTYPE> m_vertex_type_sel{GlobalVertex::UNDEFINED};
  std::unordered_map<int,double> mbd_t0_corr;

  float m_vertex;
  int m_run_number=-999;
  short m_scaledowns[64];
  float _mbd_charge_threshold = 0.5;
  short m_mbd_hits_south = 0;
  short m_mbd_hits_north = 0;
  float m_mbd_charge_south = -999;
  float m_mbd_charge_north = -999;
  float m_mbd_mean_time = -999;
  float m_mbd_time_north = -1;
  float m_mbd_time_south = -1;

  int centbin = -1;
  bool isMinBias = false;
  bool doMBEventsOnly= false;

  short nClusters=0;
  short nClustersMother=0;
  static const int MaxClusterSize = 1000;
  float cluster_e[MaxClusterSize];
  float cluster_eta[MaxClusterSize];
  float cluster_pt[MaxClusterSize];
  float cluster_phi[MaxClusterSize];
  float cluster_iso04_emcal[MaxClusterSize];
  float cluster_iso04_ihcal[MaxClusterSize];
  float cluster_iso04_ohcal[MaxClusterSize];
  float cluster_iso03_emcal[MaxClusterSize];
  float cluster_iso03_ihcal[MaxClusterSize];
  float cluster_iso03_ohcal[MaxClusterSize];
  
  float cluster_mother_e[MaxClusterSize];
  float cluster_mother_eta[MaxClusterSize];
  float cluster_mother_pt[MaxClusterSize];
  float cluster_mother_phi[MaxClusterSize];
  float cluster_mother_iso04_emcal[MaxClusterSize];
  float cluster_mother_iso04_ihcal[MaxClusterSize];
  float cluster_mother_iso04_ohcal[MaxClusterSize];
  float cluster_mother_iso03_emcal[MaxClusterSize];
  float cluster_mother_iso03_ihcal[MaxClusterSize];
  float cluster_mother_iso03_ohcal[MaxClusterSize];
  float cluster_mother_iso04_sub_emcal[MaxClusterSize];
  float cluster_mother_iso04_sub_ihcal[MaxClusterSize];
  float cluster_mother_iso04_sub_ohcal[MaxClusterSize];
  float cluster_mother_iso03_sub_emcal[MaxClusterSize];
  float cluster_mother_iso03_sub_ihcal[MaxClusterSize];
  float cluster_mother_iso03_sub_ohcal[MaxClusterSize];

  float cluster_meantime[MaxClusterSize];
  float cluster_mother_meantime[MaxClusterSize];
  float cluster_drad[MaxClusterSize];
  float cluster_mother_drad[MaxClusterSize];

  float cluster_e11e33[MaxClusterSize];
  float cluster_et1[MaxClusterSize];
  float cluster_e32e35[MaxClusterSize];
  float cluster_weta_cogx[MaxClusterSize];
  float cluster_wphi_cogx[MaxClusterSize];
  float cluster_mother_e11e33[MaxClusterSize];
  float cluster_mother_et1[MaxClusterSize];
  float cluster_mother_e32e35[MaxClusterSize];
  float cluster_mother_weta_cogx[MaxClusterSize];
  float cluster_mother_wphi_cogx[MaxClusterSize];

  float cluster_iso33[MaxClusterSize];
  float cluster_mother_iso33[MaxClusterSize];
  
  float photon_prob[MaxClusterSize];
  float photon_prob_mother[MaxClusterSize];
  float cluster_mother_bdt[MaxClusterSize];

  short nPairs =0;
  float diphoton_e[MaxClusterSize];
  float diphoton_m[MaxClusterSize];
  float diphoton_eta[MaxClusterSize];
  float diphoton_phi[MaxClusterSize];
  short diphoton_idx1[MaxClusterSize];
  short diphoton_idx2[MaxClusterSize];
  
  float diphoton_e1[MaxClusterSize];
  float diphoton_eta1[MaxClusterSize];
  float diphoton_phi1[MaxClusterSize];
  float diphoton_e2[MaxClusterSize];
  float diphoton_eta2[MaxClusterSize];
  float diphoton_phi2[MaxClusterSize];

  float vx, vy, vz;
  float vzcut;
  bool IsVtxCut = true;
  bool ScaledTriggerBit[64];
  bool LiveTriggerBit[64];
  float _emcal_cluster_emincut = 5;
  float _emcal_leadcluster_emincut = 10;
  float _emcal_cluster_etacut = 1.5;

  int count=0;
  float dimasslow = 0.;
  float dimasshigh = 1;

  bool isMC;
  bool _enablemesoninfo{false};
  bool _directphotoninfo{false};
  int processId;
  static const int nParticleTruth = 10000;
  float truth_vz=-999;
  float truth_vx=-999;
  float truth_vy=-999;
  int truthpar_n = 0;
  int truth_id[nParticleTruth];
  float truth_e[nParticleTruth];
  float truth_eta[nParticleTruth];
  float truth_phi[nParticleTruth];
  float truth_e1[nParticleTruth];
  float truth_eta1[nParticleTruth];
  float truth_phi1[nParticleTruth];
  float truth_e2[nParticleTruth];
  float truth_eta2[nParticleTruth];
  float truth_phi2[nParticleTruth];
  int truth_diphoton_dx[nParticleTruth];
  bool isconverted[nParticleTruth];
  bool isconverted1[nParticleTruth];
  bool isconverted2[nParticleTruth];
  int truth_track_id[nParticleTruth];
  bool found_diphotondecay[nParticleTruth];
  bool found_3pi0decay[nParticleTruth];
  bool found_pi0pipmdecay[nParticleTruth];

  int PDGPID = 111;
  TLorentzVector truthphoton1;
  TLorentzVector truthphoton2;

  bool doClusters =false;
  bool doJets =false;
  bool doEMCal = false;
  bool doHCal = false;
  bool doMBD = false;
  bool doZDC = false;
  bool doMBvar = false;
  bool isPythia = false;
  bool UseClusterTruthVertex = false;
  bool UseClusterVertexZero = false;
  bool isSingleGun = false;
  
  std::string m_zdcinfo_node_name= "Zdcinfo";
  float m_zdc_energy_north=-999;
  float m_zdc_energy_south=-999;

  TriggerAnalyzer *triggeranalyzer{nullptr};
  bool useEmulator = false;

  const int inputDimx{7};
  const int inputDimy{7};

  std::string jetnodenameunsub = "AntiKt_unsubtracted_r04";
  std::string jetnodenamesub = "AntiKt_Tower_r04_Sub1";
  std::string jetnodenameunsubcalib = "AntiKt_unsubtracted_r04_calib";
  std::string jetnodenamesubcalib = "AntiKt_Tower_r04_Sub1_calib";

  float _truthjet_minetcut = 5;
  float _jet_minetcut = 2;
  float _jet_etacut= 5;
  float _jet_leadminetcut = 10;

  static const int Max_jet_size = 1000;
  short nJets=0;
  float jet_e[Max_jet_size];
  float jet_pt[Max_jet_size];
  float jet_eta[Max_jet_size];
  float jet_phi[Max_jet_size];
  float jet_meantime[Max_jet_size];
  float m_jetfrac_ihcal[Max_jet_size];
  float m_jetfrac_ohcal[Max_jet_size];
  float m_jetfrac_emcal[Max_jet_size];
  float jet_calib_pt[Max_jet_size];

  short nJetsSub=0;
  float jet_sub_e[Max_jet_size];
  float jet_sub_pt[Max_jet_size];
  float jet_sub_eta[Max_jet_size];
  float jet_sub_phi[Max_jet_size];
  float jet_sub_meantime[Max_jet_size];
  float m_jet_subfrac_ihcal[Max_jet_size];
  float m_jet_subfrac_ohcal[Max_jet_size];
  float m_jet_subfrac_emcal[Max_jet_size];
  float jet_sub_calib_pt[Max_jet_size];
  float jet_sub_UE_emcal[Max_jet_size];
  float jet_sub_UE_ihcal[Max_jet_size];
  float jet_sub_UE_ohcal[Max_jet_size];
  bool isdijet;

  int nTruthJets=0;
  float truth_jet_e[Max_jet_size];
  float truth_jet_pt[Max_jet_size];
  float truth_jet_eta[Max_jet_size];
  float truth_jet_phi[Max_jet_size];

  int npart, ncoll;
  float bimp;

  float totalemcalenergy{0};
  float totalihcalenergy{0};
  float totalohcalenergy{0};
  float totalcaloenergy{0};
  float totalemcal_et{0};
  float totalihcal_et{0};
  float totalohcal_et{0};
  float totalcalo_et{0};

  float truth_sumet{0};
  
  RawClusterContainer::ConstIterator hiter;
  RawClusterContainer::ConstIterator hiter2;
  RawClusterContainer::ConstIterator hiter_mother;

  PHHepMCGenEventMap* m_genevtmap = nullptr;
  PHG4TruthInfoContainer* m_truthinfo = nullptr;

  std::unordered_map<int, HepMC::GenParticle*> m_hepmc_by_barcode;
  std::unordered_map<int, PHG4Particle*> m_g4_by_id;
  std::unordered_map<int, PHG4Particle*> m_g4_by_barcode;
  std::unordered_set<int> m_seen_barcodes;

  std::vector<int> baryons{2212,2112,2224,2214,2114,1114,3122,3222,3212,3112,
    3224,3214,3114,3322,3312,3324,3314,3334,4122,4222,4212,4112,4224,4214,
    4114,4232,4312,4324,4314,4332,4334,4412,4422,4414,4424,4432,4434,4444,
    5122,5112,5212,5222,5114,5214,5224,5132,5232,5312,5322,5314,5324,5332,
    5334,5142,5242,5412,5422,5414,5424,5342,5432,5434,5442,5444,5512,5522,
    5514,5524,5532,5534,5542,5544,5554};

};

#endif
