#define ORGANL_VERSION "| JKmodified_against_allolio@55a0dbf598d8 | "

#include <time.h>
#include <unordered_set>
#include <map>
#include <deque>
#include "config_ng.hpp"
#include "mesh.hpp"
#include "property.hpp"
#include "collide_nb.hpp"
#include "face_eval.hpp"
#include "geocontrol.hpp"
#include "energy.hpp"
#include "nagata.hpp"
//typedef Membrane Entity; // A stand-in [BF: a stand-in for what?] Generic things, like proteins/membranes.
#include "interaction.hpp"
#include "blockparser.hpp"
#include "checkqg1.hpp"
#include <filesystem>             // to make "output/" directory to store outputs 
namespace fs = std::filesystem;   // !!   use -std=c++17 flag    !!
#include "simulation.hpp"
#include "monte_carlo.hpp"
// #include "combomove.hpp"     // Not used anymore
#include "deep_move.hpp"
#include "lipid.hpp"
#include "remesh.hpp"
#include "interaction_potentials.hpp"
#include <cstring>



int main(int argc, char **argv) {

  /* ----------------------- *
   * Parse input arguments   *
   * ----------------------- */
  cout << "OrganL 1.3 development | "<< ORGANL_VERSION << " | " << __DATE__ << " " << __TIME__ << endl;
  cout << "---------------------------------------------" << endl;
  cout << "Cite: Allolio, Fábián, Dostalík, Biophys. J.  " << endl;
  cout << "https://doi.org/10.1016/j.bpj.2024.04.028" << endl;
  cout << "---------------------------------------------" << endl;

  if (argc <= 1) {
    // No arguments: run an example
    cout << "No input file specified. Usage is organl {filename.obj | MULTI } [ ADE | "
            "CHF | EAP | EAH | DCH | DCG | CYL | SPH | DGO | SLACK ] [ LIP ] [ BNE | TAU ] \n";
    exit(-1);
  }
  string filename;

  FaceVertexMesh* fvm;
  Energy *dchf;
  LipidDB *ldb = NULL;
  bool bne = false;
  bool tau = false;
  bool mix = false;
  bool multi = false;
  bool ldbloaded = false;
  int Entitycounter = 0;
  int counter=0;
  Membrane *pmmb;
  char *meshname;
  char *functional;
  char type[]="MEMB";
  string current;
  vector<string> line;
  ifstream hfile;
  Simulation sim;
  SimulationSetup setup;
  InteractionFactory ifac;

  if(strcmp(argv[1], "MULTI") !=0)
  {
     filename=argv[0];
     line.resize(argc-1);
     int i=1;
     while(i<argc)
     {line[i-1]=argv[i]; i++;}
     Entitycounter=1;
  }
  else{multi=true;
  Entitycounter=0;
  cout << "MULTI ENTITY SIMULATION REQUESTED. Reading mesh list from entities.txt..." << endl;
  hfile.open("entities.txt");
  if (hfile.fail())
    exit(-1);

  while (!hfile.eof()) {
    getline(hfile, current);
    Entitycounter++;
  }
  Entitycounter--;
  hfile.clear();
  hfile.seekg(0);
  getline(hfile, current);
  Tokenize(current, &line, " \t\r");
  }
   setup.ReserveEntities(Entitycounter);
  sim.Moves.resize(Entitycounter);
 
  cout << "READING CONTROL PARAMS from control.txt..." << endl;
  if (!setup.ReadProperties("control.txt")) {
    cout << "ERROR: FAILED TO READ CONTROL PARAMETERS from control.txt: File "
            "not found"
         << endl;
    exit(-1);
  };
  if (setup.getEffectiveLipidModel()) {
      cout << "Using Effective Lipid DB Model" << endl;
      ldb = new EffectiveLipidDB();
  } else {
      ldb = new LipidDB();
  }
  while(counter<Entitycounter)
  {
  filename=line[0];
  if (line.size() > 1) {
    if (strcmp(line[1].c_str(), "ADE") == 0) {
      dchf = new DCADEHelfrichEnergy;
      cout << "ADE Energy " << endl;
    } else if (strcmp(line[1].c_str(), "CHF") == 0) {
      dchf = new ConstraintHelfrichEnergy;
      cout << "Constrained Helfrich Energy " << endl;

    } else if (strcmp(line[1].c_str(), "EAH") == 0) {
      dchf = new ElasticAreaHelfrichEnergy;
      cout << "Elastic Area  Helfrich Energy " << endl;
    } else if (strcmp(line[1].c_str(), "EAP") == 0) {
      dchf = new HelfrichElasticAreaPressure;
      cout << "Pressure + Elastic Area Helfrich Energy " << endl;
    } else if (strcmp(line[1].c_str(), "DCG") == 0) {
      dchf = new DoubleConstraintGHelfrichEnergy;
      cout << " Doubly Constrained Helfrich Energy with Gaussian Curvature"
           << endl;
      cout << " Bonnet-Boundary terms are OFF by default" << endl;
       } else if (strcmp(line[1].c_str(), "DGO") == 0) {
      dchf = new DoubleConstraintGOsmHelfrichEnergy;
      cout << " Doubly Constrained Helfrich Energy with Gaussian Curvature and Osmotic Pressure"
           << endl;
      cout << " Bonnet-Boundary terms are OFF by default" << endl;
    } else if (strcmp(line[1].c_str(), "SLACK") == 0) {
      dchf = new SlackHelfrichEnergy;
      cout << " Slack Double Constrained Helfrich Energy with Gaussian Curvature and Osmotic Pressure"
           << endl;
      cout << " Bonnet-Boundary terms are OFF by default" << endl;
      }
      else if (strcmp(line[1].c_str(), "DCH") == 0) {
      dchf = new DoubleConstraintHelfrichEnergy;
      cout << "Constrained Helfrich Energy with Area Elasticity" << endl;
    } else if (strcmp(line[1].c_str(), "SPH") == 0) {
      dchf = new DCHSphereEnergy;
      cout << "DCH Energy with Spherical Restraint" << endl;
    } else if (strcmp(line[1].c_str(), "CYL") == 0) {
      dchf = new DCHCylinderEnergy;
      cout << "DCH Energy with Cylinder Restraint" << endl;
    } else if (strcmp(line[1].c_str(), "LIP") == 0) {
      mix = true;
      dchf = new DoubleConstraintHelfrichEnergy;
    } else if (strcmp(line[1].c_str(), "BNE") == 0) {
      bne = true;
      dchf = new DoubleConstraintHelfrichEnergy;
    } else if (strcmp(line[1].c_str(), "TAU") == 0) {
      tau = true;
      dchf = new DoubleConstraintHelfrichEnergy;
    }

    else {
      cout << "Cannot understand Energy Functional selection exiting. " << endl;
      exit(-1);
    }

  } else {
    dchf = new DoubleConstraintHelfrichEnergy;
    cout << "Constrained Helfrich Energy with Area Elasticity" << endl;
  }

  if (setup.getEffectiveLipidModel()) {
    DoubleConstraintGOsmHelfrichEnergy *dgo = dynamic_cast<DoubleConstraintGOsmHelfrichEnergy *>(dchf);
    if (dgo != NULL) {
      dgo->setEffectiveLipidModel(true);
    } else {
      cerr << "WARNING: EffectiveLipidModel is enabled, but selected energy functional is not DGO. The Cmix (H*K) cross term will be neglected." << endl;
    }
  }

  if (line.size() > 2) {
    if (strcmp(line[2].c_str(), "LIP") == 0) {
      mix = true;
    }
    if (strcmp(line[2].c_str(), "BNE") == 0) {
      bne = true;
    }
    if (strcmp(line[2].c_str(), "TAU") == 0) {
      tau = true;
      bne = false;
    }
  }

  if ( line.size() > 3) {
    if (strcmp(line[3].c_str(), "LIP") == 0) {
      mix = true;
    }
    if (strcmp(line[3].c_str(), "BNE") == 0) {
      bne = true;
    }
    if (strcmp(line[3].c_str(), "TAU") == 0) {
      tau = true;
      bne = false;
    }
  }

  cout << "READING MESH from " + filename + "...\n";
  fvm= new FaceVertexMesh;
  if (!fvm->LoadObj(filename)) {
    cout << "ERROR: file " + filename + " could not be loaded!" << endl;
    return 1;
  }
  Energy &chf = *dchf;

  if (mix && !ldbloaded) {
    cout << "LIPID MIXING ENABLED.\nREADING LIPID PROPERTIES from lipids.txt..." << endl;
    if (!ldb->LoadLipids("lipids.txt")) {
      cerr << "Failed to load lipid database expected in lipids.txt. File not "
              "found"
           << endl;
      exit(-1);
    }
    else { ldbloaded = true ;}
    // ldb.DisplayLipids();
    pmmb = new MixedMembrane(chf);
  } else {
    pmmb = new Membrane(chf);
  }

  /* ----------------------- *
   * Set up stuff... *
   * ----------------------- */
  //Membrane &mmb = *pmmb;
  pmmb->FromMesh(*fvm);
  pmmb->SaveToFile("test"+to_string(counter)+".obj");
  if (mix)
    ((MixedMembrane *)pmmb)->SetLipids(ldb);
  /*
   *
   */
  if(!multi)
  {
  cout << "READING FACE PROPERTIES from props.txt..." << endl;
  if (!pmmb->ReadFaceProperties("props.txt")) {
    cout << "ERROR: FAILED TO READ FACE PROPERTIES from props.txt" << endl;
    exit(-1);
      cout << "READING BLOCKS from blocks.txt..." << endl;
  if (!ParseBlocks("blocks.txt", pmmb))
    cout << "No blocks.txt file read. Leaving geometry free" << endl;
  }
  }
  else
  {
  cout << "READING FACE PROPERTIES from props"<<counter<<".txt..." << endl;
  if (!pmmb->ReadFaceProperties("props"+to_string(counter)+".txt")) {
    cout << "ERROR: FAILED TO READ FACE PROPERTIES from props"<<counter<<".txt" << endl;
    exit(-1);
    cout << "READING BLOCKS from blocks"<<counter<<".txt..." << endl;
    if (!ParseBlocks("blocks"+to_string(counter)+".txt", pmmb))
    cout << "No blocks"<<counter<<".txt file read. Leaving geometry free" << endl;
  }
      
  }

  if (bne) {
    cout << "ADDING GAUSS-BONNET GEODESIC EDGE TERMS" << endl;
    BonnetEdgeFactory *bnef=new BonnetEdgeFactory;
    pmmb->setBoundaryEnergy(*bnef);
  }
  if (tau) {
    cout << "ADDING LINE-TENSION EDGE TERMS" << endl;
    TauEdgeFactory *tnef=new TauEdgeFactory;
    pmmb->setBoundaryEnergy(*tnef);
  }
  if (setup.DomainTension()) {
    if (bne) {
      cout << "ADDING GAUSS-BONNET GEODESIC DOMAIN TERMS" << endl;
      BonnetEdgeFactory *bnef=new BonnetEdgeFactory;
      pmmb->setBoundaryEnergy(*bnef, true);
    }
    if (tau) {
      cout << "ADDING LINE-TENSION DOMAIN TERMS" << endl;
      TauEdgeFactory *tnef=new TauEdgeFactory;
      pmmb->setBoundaryEnergy(*tnef, true);
    }
  }
  setup.SetEnergyParams(&chf,counter);
  ANormalMove *anormal;
  VertexMove *vertex;
  DeepVertexMove *dvm;
  LipidMixMove *lmm;
  
  bool dvmonlyflag = setup.DeepVertexOnly();
  // Defaults
  if (dvmonlyflag) {
    cout << "Using DeepVertexMove only" << endl;
    dvm=new DeepVertexMove;
    dvm->maxstepsz = 0.1;
    sim.Moves[counter].push_back(dvm);
  } else {
    anormal=new ANormalMove;
    vertex=new VertexMove;
    vertex->maxstepsz = 0.1 * 1.2;
    sim.Moves[counter].push_back(vertex);
    //sim.Moves[counter].push_back(vertex);

    sim.Moves[counter].push_back(anormal);
  }
  if (mix)
  {   lmm=new LipidMixMove; 
      lmm->maxstepsz = 0.1;
      sim.Moves[counter].push_back(lmm);
      if(setup.getProteinsBlocked()) lmm->protmove=false;
  }

   sim.AddEntity(pmmb);
   // Adding Moves
   
  // Done Reading.
  counter++;
  if(multi)
    {  //  string current;
        line.clear();
        getline(hfile, current);
       Tokenize(current, &line, " \t\r");
    }
  }

  cout << "----------------------------------------------" << endl;
  
  cout << "GLOBAL" << endl;
   
  cout << "READING INTERACTION TABLE from interaction.txt" << endl;
  bool interactions=true;
  if(! ifac.LoadInteractionTable("interaction.txt"))
    { cout << "No interactions.txt file found. Disabling tabulated through space interactions" << endl; interactions=false;}
  
  
  
  if(interactions)
  {
    cout << "ADDING THROUGH SPACE INTERACTIONS" << endl;
    sim.interaction=&ifac;
  }
 
 
  
  AlexanderMove rmsh;
  sim.SetUp(setup);
  sim.Remesher = &rmsh;
  sim.Init();
  


  string OutputFolder = "output";
  if (fs::is_directory(OutputFolder) and fs::exists(OutputFolder)) {
    // If folder exists, it deletes the directory and its content first
    fs::remove_all(OutputFolder);
  }
  fs::create_directory(OutputFolder);
  cout << "RUN?" << endl;
  sim.Run();

  return 0;
}
