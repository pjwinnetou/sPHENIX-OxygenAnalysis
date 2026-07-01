#if ROOT_VERSION_CODE >= ROOT_VERSION(6,00,0)
#include <fstream>
#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <phool/recoConsts.h>
#include <fun4all/Fun4AllNoSyncDstInputManager.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllUtils.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>

#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllOutputManager.h>

#include <G4_Global.C>
#include <GlobalVariables.C>
#include <mbd/MbdReco.h>
#include <globalvertex/GlobalVertexReco.h>
//#include <calotowerbuilder/CaloTowerBuilder.h>
#include <caloreco/CaloTowerBuilder.h>
#include <caloreco/CaloWaveformProcessing.h>

#include <ffamodules/FlagHandler.h>
#include <ffamodules/HeadReco.h>
#include <ffamodules/SyncReco.h>
#include <ffamodules/CDBInterface.h>

#include <caloreco/CaloTowerBuilder.h>
#include <caloreco/CaloTowerCalib.h>
#include <caloreco/CaloTowerStatus.h>
#include <caloreco/CaloWaveformProcessing.h>
#include <caloreco/DeadHotMapLoader.h>
#include <caloreco/RawClusterBuilderTemplate.h>
#include <caloreco/PhotonClusterBuilder.h>
#include <caloreco/RawClusterDeadHotMask.h>
#include <caloreco/RawClusterPositionCorrection.h>
#include <caloreco/TowerInfoDeadHotMask.h>

//#include <clusteriso/ClusterIso.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>
#include <jetbase/FastJetAlgo.h>
#include <jetbackground/CopyAndSubtractJets.h>
#include <jetbackground/DetermineTowerBackground.h>
#include <jetbackground/FastJetAlgoSub.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbackground/SubtractTowers.h>
#include <jetbackground/SubtractTowersCS.h>
#include <jetbase/JetCalib.h>

// #include <runtowerinfo/RunTowerInfo.h>
#include <caloana/CaloAna.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtContainerV1.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/GlobalVertexReco.h>
#include <mbd/MbdReco.h>
#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>
#include <g4centrality/PHG4CentralityReco.h>

#include <centrality/CentralityReco.h>
#include <calotrigger/MinimumBiasClassifier.h>
#include <zdcinfo/ZdcReco.h>

#include <HIJetReco.C>
//#include <Calo_Calib.C>
#include "Calo_Calib_local.C"

#include <sstream>
#include <fstream>
#include <string>
#include <TSQLServer.h>
#include <TSQLResult.h>
#include <TSQLRow.h>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libfun4allraw.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libcaloana.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libg4vertex.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libg4jets.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libclusteriso.so)
R__LOAD_LIBRARY(libg4centrality.so)
R__LOAD_LIBRARY(libcentrality.so)
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libFROG.so)


#endif

void get_scaledowns(int runnumber, int scaledowns[])
{

  TSQLServer *db = TSQLServer::Connect("pgsql://sphnxdaqdbreplica:5432/daq","phnxro","");

  if (db)
  {
    printf("Server info: %s\n", db->ServerInfo());
  }
  else
  {
    printf("bad\n");
  }


  TSQLRow *row;
  TSQLResult *res;
  TString cmd = "";
  char sql[1000];


  for (int is = 0; is < 64; is++)
  {
    sprintf(sql, "select scaledown%02d from gl1_scaledown where runnumber = %d;", is, runnumber);
    printf("%s \n" , sql);

    res = db->Query(sql);

    int nrows = res->GetRowCount();

    int nfields = res->GetFieldCount();
    for (int i = 0; i < nrows; i++) {
      row = res->Next();
      for (int j = 0; j < nfields; j++) {
        scaledowns[is] = stoi(row->GetField(j));
      }
      delete row;
    }

    delete res;
  }
  delete db;
}

void Fun4All_macro_data_oxygen(const char* infile="dst_calofitting-00082492-part079.list", bool isMC=false)
{
    /*std::string fullpatchfile = std::string("filelists/data/ana509/") + infile;
    const char* infile_ = fullpatchfile.c_str();
    std::string inputlist(infile_);
    size_t last_dot = inputlist.find_last_of('.');
    std::string outputdirname;
    if (last_dot != std::string::npos) {
      outputdirname = inputlist.substr(0, last_dot);
    } else {
      outputdirname = inputlist;
    }*/
    const char *filelistlocation = "/sphenix/user/jpark4/sPHENIX_software/CaloTreeMaker/run/filelists/run25oo/split_lists_wMBDUpdate/";
    std::string fullpatchfile = std::string(filelistlocation)+ infile;
    const char* infile_ = fullpatchfile.c_str();
    std::string inputlist(infile);
    size_t last_dot = inputlist.find_last_of('.');
    std::string outputdirname;
    if (last_dot != std::string::npos) {
      outputdirname = inputlist.substr(0, last_dot);
    } else {
      outputdirname = inputlist;
    }

    double mbdzvtxcut  = 0;
    string vtxstr = Form("VtxCut%.f",mbdzvtxcut);
    //string outdir = Form("/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/Ana536_%s_%s/",vtxstr.c_str(),outputdirname.c_str());
    //string outdir = Form("/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/TTrees/Data/Pro001_pcdb001_v001_%s_%s/",vtxstr.c_str(),outputdirname.c_str());
    string outdir = Form("/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/TTrees/Data/Pro001_pcdb001_v001_%s_%s/",vtxstr.c_str(),outputdirname.c_str());
    void * dirf = gSystem->OpenDirectory(outdir.c_str());
    if(dirf) gSystem->FreeDirectory(dirf);
    else {gSystem->mkdir(outdir.c_str(), kTRUE);}
    
    std::cout << "infile : " << infile_ <<std::endl;
    std::ifstream infilestream(infile_);
    
    if (!infilestream.is_open()) {
      std::cerr << "Error opening file: " << infile_ << std::endl;
      return;
    }
    
    std::string firstfilename;
    if (infilestream >> firstfilename) {
      std::cout << "First filename: " << firstfilename << std::endl;
    } else {
      std::cerr << "Error reading first filename or file is empty!" << std::endl;
      return;
    }
    infilestream.clear();
    infilestream.seekg(0, std::ios::beg); 

    std::string outputdirname_ = outputdirname.substr(outputdirname.find_last_of("/\\") + 1);
    const char *outfile = Form("%s/outtree_%s.root",outdir.c_str(),outputdirname_.c_str());

    std::cout << "final outfile : " << outfile << std::endl;

    Fun4AllServer *se = Fun4AllServer::instance();
    int verbosity = 0;

    se->Verbosity(verbosity);

    pair<int, int> runseg = Fun4AllUtils::GetRunSegment(firstfilename.c_str());
    int runnumber = runseg.first;
    int segment = runseg.second;

    //===============
    // conditions DB flags
    //===============

    // global tag
    recoConsts *rc = recoConsts::instance();
    rc->set_StringFlag("CDB_GLOBALTAG", "newcdbtag");
    rc->set_uint64Flag("TIMESTAMP", runnumber);
    
    //MBD Global Reco  
    MbdReco *mbdreco = new MbdReco();
    se->registerSubsystem(mbdreco);
    GlobalVertexReco *gvertex = new GlobalVertexReco();
    se->registerSubsystem(gvertex);

    //Process calo calib
    Process_Calo_Calib();
    
    ZdcReco *zdcreco = new ZdcReco();
    zdcreco -> set_zdc1_cut(0.0);
    zdcreco -> set_zdc2_cut(0.0);
    se -> registerSubsystem( zdcreco );
    
    
    //cluster
    std::string emc_prof = getenv("CALIBRATIONROOT");
    emc_prof += "/EmcProfile/CEMCprof_Thresh30MeV.root";
    RawClusterBuilderTemplate *ClusterBuilder= new RawClusterBuilderTemplate("EmcRawClusterBuilderTemplate");
    ClusterBuilder->Detector("CEMC");
    ClusterBuilder->set_threshold_energy(0.070);  // for when using basic calibration
    ClusterBuilder->LoadProfile(emc_prof);
    ClusterBuilder->set_UseTowerInfo(1);  // to use towerinfo objects rather than old RawTower
    ClusterBuilder->set_UseAltZVertex(1); // Use MBD Vertex for vertex-based corrections
    ClusterBuilder->setOutputClusterNodeName("CLUSTERINFO_CEMC");
    ClusterBuilder->setSubclusterSplitting(true);
    ClusterBuilder->set_min_cluster_E_saved(5);
    //se->registerSubsystem(ClusterBuilder);
    
    RawClusterBuilderTemplate *ClusterBuilderMother = new RawClusterBuilderTemplate("EmcRawClusterBuilderTemplateMother");
    ClusterBuilderMother->Detector("CEMC");
    ClusterBuilderMother->set_threshold_energy(0.070);  // for when using basic calibration
    ClusterBuilderMother->LoadProfile(emc_prof);
    ClusterBuilderMother->set_UseTowerInfo(1);  // to use towerinfo objects rather than old RawTower
    ClusterBuilderMother->set_UseAltZVertex(1); // Use MBD Vertex for vertex-based corrections
    ClusterBuilderMother->setOutputClusterNodeName("CLUSTERINFO_CEMC_MOTHER");
    ClusterBuilderMother->setSubclusterSplitting(false);
    ClusterBuilderMother->set_min_cluster_E_saved(3);
    se->registerSubsystem(ClusterBuilderMother);

    std::vector<std::string> bdt_feature_list = {"vertex_z", "cluster_eta", "e11_over_e33", "et1", "et2", "et3", "et4"};
    PhotonClusterBuilder *photoncluster = new PhotonClusterBuilder("PhotonClusterBuilder");
    photoncluster->Verbosity(1);
    photoncluster->set_do_bdt(true);
    photoncluster->set_bdt_model_file("/sphenix/user/shuhangli/ppg12/FunWithxgboost/binned_models/model_base_v3E_single_tmva.root");
    photoncluster->set_bdt_feature_list(bdt_feature_list);
    //photoncluster->set_input_cluster_node("CLUSTERINFO_CEMC");
    photoncluster->set_output_photon_node("PHOTONCLUSTER");
    photoncluster->set_shower_shape_min_tower_energy(0.07);
    photoncluster->set_ET_threshold(5);
   // se->registerSubsystem(photoncluster);

    PhotonClusterBuilder *photonclustermother = new PhotonClusterBuilder("PhotonClusterBuilderMother");
    photonclustermother->Verbosity(1);
    photonclustermother->set_do_bdt(true);
    photonclustermother->set_bdt_model_file("/sphenix/user/shuhangli/ppg12/FunWithxgboost/binned_models/model_base_v3E_single_tmva.root");
    photonclustermother->set_bdt_feature_list(bdt_feature_list);
    photonclustermother->set_input_cluster_node("CLUSTERINFO_CEMC_MOTHER");
    photonclustermother->set_output_photon_node("PHOTONCLUSTERMOTHER");
    photonclustermother->set_ET_threshold(5);
    photonclustermother->set_shower_shape_min_tower_energy(0.07);
    se->registerSubsystem(photonclustermother);
  
    //Jets
    std::string jetreco_input_prefix = "TOWERINFO_CALIB";
    HIJETS::is_pp = false;
    HIJETS::do_flow = 0;
    HIJetReco();
    JetReco *jetreco = new JetReco();
    jetreco->add_input(new TowerJetInput(Jet::CEMC_TOWERINFO_RETOWER, jetreco_input_prefix));
    jetreco->add_input(new TowerJetInput(Jet::HCALIN_TOWERINFO, jetreco_input_prefix));
    jetreco->add_input(new TowerJetInput(Jet::HCALOUT_TOWERINFO, jetreco_input_prefix));
    jetreco->add_algo(new FastJetAlgoSub(Jet::ANTIKT, 0.4), "AntiKt_unsubtracted_r04");
    jetreco->set_algo_node("ANTIKT");
    jetreco->set_input_node("TOWER");
    se->registerSubsystem(jetreco);

    //HIJETS::is_pp = false;
    //HIJetReco();
    /*JetReco *jetrecosub = new JetReco();
    jetrecosub->add_input(new TowerJetInput(Jet::CEMC_TOWERINFO_RETOWER, jetreco_input_prefix));
    jetrecosub->add_input(new TowerJetInput(Jet::HCALIN_TOWERINFO, jetreco_input_prefix));
    jetrecosub->add_input(new TowerJetInput(Jet::HCALOUT_TOWERINFO, jetreco_input_prefix));
    jetrecosub->add_algo(new FastJetAlgoSub(Jet::ANTIKT, 0.4), "AntiKt_Tower_r04_Sub1");
    jetrecosub->set_algo_node("ANTIKT");
    jetrecosub->set_input_node("TOWER");
    se->registerSubsystem(jetrecosub);
    */

    JetCalib *jetCalib04 = new JetCalib("JetCalib04");
    jetCalib04->set_InputNode("AntiKt_unsubtracted_r04");
    jetCalib04->set_OutputNode("AntiKt_unsubtracted_r04_calib");
    jetCalib04->set_JetRadius(0.4);
    jetCalib04->set_ZvrtxNode("GlobalVertexMap");
    jetCalib04->set_ApplyZvrtxDependentCalib(true);
    jetCalib04->set_ApplyEtaDependentCalib(true);
    se->registerSubsystem(jetCalib04);

    JetCalib *jetCalib04Sub = new JetCalib("JetCalib04Sub");
    jetCalib04Sub->set_InputNode("AntiKt_Tower_r04_Sub1");
    jetCalib04Sub->set_OutputNode("AntiKt_Tower_r04_Sub1_calib");
    jetCalib04Sub->set_JetRadius(0.4);
    jetCalib04Sub->set_ZvrtxNode("GlobalVertexMap");
    jetCalib04Sub->set_ApplyZvrtxDependentCalib(true);
    jetCalib04Sub->set_ApplyEtaDependentCalib(true);
    se->registerSubsystem(jetCalib04Sub);

    Fun4AllInputManager *intower = new Fun4AllDstInputManager("DST_TOWERS");
    Fun4AllInputManager *intower2 = new Fun4AllDstInputManager("DST_ZDC");
    std::string calo_infilename;
    std::string zdc_infilename;
    while(infilestream >> calo_infilename >> zdc_infilename){
      intower->AddFile(calo_infilename.c_str());
      intower2->AddFile(zdc_infilename.c_str());
      std::cout << "calo input file : " << calo_infilename.c_str() << std::endl;
      std::cout << "zdc input file : " << zdc_infilename.c_str() << std::endl;
    }
    se->registerInputManager(intower);
    se->registerInputManager(intower2);

    MinimumBiasClassifier *mb = new MinimumBiasClassifier();
    mb -> Verbosity(0);
    mb -> setSpecies(MinimumBiasInfo::SPECIES::OO);
    se -> registerSubsystem( mb );

    CentralityReco *cr = new CentralityReco( );
    cr -> Verbosity(0);
    se -> registerSubsystem( cr );

    int m_scaledowns[64];
    get_scaledowns(runnumber,m_scaledowns);
    for(int i=0;i<64;i++){
      std::cout << "scaledowns " << i << " : " << m_scaledowns[i] << std::endl;
    }
    
    CaloAna *ca = new CaloAna("caloana",outfile,isMC);
    ca->SetMbdZVtxCut(mbdzvtxcut);
    ca->SetRunNumber(runnumber);
    ca->SetScaledowns(m_scaledowns);
    ca->EnableMesonInfo(false);
    ca->SetUseOfClusters(false);
    ca->SetUseOfMBVar(true);
    ca->SetUseOfZDC(true);
    ca->SetUseOfJets(true);
    ca->SetUseMBEventsOnly(false);
    ca->SetJetRecoMinPtCut(5);
    se->registerSubsystem(ca);

    std::cout << "now run..." << std::endl;
    se->run();
    se->End();
    std::cout << "ok done.. " << std::endl;

    delete se;
}
