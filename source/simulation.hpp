#pragma once
#define INVALID_RATE -61234
#define MC_INVALID -1
class SimulationProperty {
  public:
    // constructors
    SimulationProperty() {}
    SimulationProperty(string pname) { name = pname; }

    // methods
    inline void setProperty(double prop) { value = prop; }

    inline void setSProperty(string prop) { svalue = prop; }
    inline double getProperty(void) { return value; }

    inline string getSProperty(void) { return svalue; }
    string getName(void) { return name; }

  private:
    string svalue;
    string name;
    double value;
};

class SimulationSetup {
  public:
    SimulationSetup() {
      chf.resize(1);
      chf[0]=NULL;
      Edef.resize(1);
      Edef[0].clear();
      Elam.clear();
      Elam.resize(1);
      Elam[0].clear();
      DefRate.resize(1);
      DefRate[0].clear();
    }
    bool ReadProperties(string file);
    bool ReserveEntities(int num)
    { 
      chf.resize(num);
      Edef.resize(num);
      Elam.resize(num);
      DefRate.resize(num);
      Step.resize(num);
      return true;
    }
    bool AddProperty(SimulationProperty &sp) {
      props.insert(make_pair(sp.getName(), sp));
      return true;
    }

    int getNumberOfMonteCarloSteps() {
      if (props.find("nMCSteps") != props.end())
        return (int)(props["nMCSteps"]).getProperty();
      return 20000;
    }

    int getOutputFrequency() {
      if (props.find("writeEvery") != props.end())
        return (int)(props["writeEvery"]).getProperty();
      return 1000;
    }
    
     bool getProteinsBlocked() {
      if (props.find("BlockPMove") != props.end())
        return (bool)(props["BlockPMove"]).getProperty();
      return false;
    }

    string getReportFile() {
      if (props.find("RFile") != props.end())
        return props["RFile"].getSProperty();
      return string("report.log");
    }

    int getReportFreq() {
      if (props.find("RFreq") != props.end())
        return (int)(props["RFreq"]).getProperty();
      return -1;
    }

    int getRemeshingSession() {
      if (props.find("remeshEvery") != props.end())
        return (int)(props["remeshEvery"]).getProperty();
      return -1;
    }

    int getRemeshingIterations() {
      if (props.find("remeshIter") != props.end())
        return (int)(props["remeshIter"]).getProperty();
      return 100;
    }
    int getRateFrequency() {
      if (props.find("updateDefEvery") != props.end())
        return (int)(props["updateDefEvery"]).getProperty();
      return -1;
    }

    double getRate(int index, int entindex) {
      if (index >= DefRate[entindex].size())
        return 0;
      else
        return DefRate[entindex][index];
    }

    bool DeepVertexOnly() {
      if (props.find("DeepVertexOnly") != props.end())
        return true;
      else
        return false;
    }

    bool DomainTension() {
      if (props.find("DomainTension") != props.end())
        return true;
      else
        return false;
    }

    bool SetDef(int index, double def, int entindex=0) {
      if (index >= chf[entindex]->defaults.size()) {
        cerr << "DEF: Value is out of range for energy: " << index << " Entity " << entindex 
            << " Maximum number is  " << chf[entindex]->defaults.size() - 1 << endl;
        exit(-1);
      }
      chf[entindex]->defaults[index] = def;
      return true;
    }

    int getRefreshNeighborsFrequency() {
      if (props.find("updateNghbrsEvery") != props.end())
        return (int)(props["updateNghbrsEvery"]).getProperty();
      return 200;
    }

    int getAutoTuneLimit() {
      if (props.find("autoTuneUntil") != props.end())
        return (int)(props["autoTuneUntil"]).getProperty();
      return 0;
    }

    double getBeta() {
      if (props.find("Beta") != props.end())
        return (double)(props["Beta"]).getProperty();
      return 1.0;
    }

    double getNeighborhoodRadius() {
      if (props.find("nghbRadius") != props.end())
        return (props["nghbRadius"]).getProperty();
      return 1e18;
    }

    bool getEffectiveLipidModel() {
      if (props.find("EffectiveLipidModel") != props.end())
        return (bool)(props["EffectiveLipidModel"]).getProperty();
      return false;
    }

    bool SetEnergyParams(Energy *e, int entindex=0) {
      if (Elam[entindex].size() > e->lambdas.size()) {
        if (e->lambdas.size() > 0)
          cerr << "WARNING LAMBDA Index out of Energy range, values higher than "
              << e->lambdas.size() - 1 << " will be ignored ( Entitity "<< entindex << ")" << endl;
        else
          cerr << "WARNING LAMBDAS will be ignored" << endl;
      }
      if (Elam[entindex].size() < e->lambdas.size())
        cerr << "WARNING NOT Enough LAMBDA Values provided: " << e->lambdas.size()
            << " required ( Entitity "<< entindex << ")" << endl;
      if (Edef[entindex].size() < e->defaults.size()) {
        cerr << "ERROR NOT Enough DEF Values provided: " << e->defaults.size()
            << " required ( Entitity "<< entindex << ")" << endl;
        exit(-1);
      }
      for (int i = 0; i != e->lambdas.size(); i++) {
          cout << i << endl;
        if (Elam[entindex][i] != LAMBDA_DEFAULT)
          e->lambdas[i] = Elam[entindex][i];
        if (i < e->defaults.size()) {
          if (Edef[entindex][i] != INVALID_BULK)
            e->defaults[i] = Edef[entindex][i];
        } else if (i > 0 and (i >= e->defaults.size() - 1 and i>= e->lambdas.size()) ) {
          cerr << "DEF or LAMBDA: Value is out of range for energy: " << i
              << " Maximum number is DEF  " << e->defaults.size() - 1  << " or LAMBDA " << e->lambdas.size()-1  <<  " ( Entitity "<< entindex << ")" << endl;
          exit(-1);
        }
      }
      chf[entindex] = e;
      // cout << "params set " << endl;
      return true;
    }

    vector< vector< double> > Edef;
    vector< vector< double> > Step;

  private:
    unordered_map<string, SimulationProperty> props;
    vector <Energy *> chf;
    vector< vector< double> > Elam;
    vector< vector< double> > DefRate;
};

bool SimulationSetup::ReadProperties(std::string file) {
  // Format: * name value
  // lines that not begin with * are ignored
  ifstream hfile;
  hfile.open(file.c_str());
  if (hfile.fail())
    return false;
  string current;
  while (!hfile.eof()) {
    vector<string> line;
    getline(hfile, current);
    int htokens = Tokenize(current, &line, " \t\r");
    if (htokens < 3)
      continue;
    // cout << line[1] << " "<< line[2] << endl;

    if (line[0] == "S") {
      SimulationProperty sprop(line[1]);
      if (line.size() >= 3) {
        if (isNumber(line[2]))
          sprop.setProperty(atof(line[2].c_str()));
        else
          sprop.setSProperty(line[2]);
      }
      AddProperty(sprop);
    }
    // New Format. Entity E/M DEF Incr
    string key, notifier;
    double value;
    int index, entindex;
    if(line[0] == "E" or line[0] == "M"){key=line[1]; notifier=line[0]; index=atoi(line[2].c_str()); value=atof(line[3].c_str()) ; entindex=0;}
    if(isdigit(line[0].c_str()[0])){key=line[2]; notifier=line[1]; index=atoi(line[3].c_str()); value=atof(line[4].c_str()) ; entindex=atoi(line[0].c_str());}


        // Old Format Need to ensure Edef etc are large enough!
    if ( notifier == "E") {
      if ( key == "DEF") {
        if (Edef[entindex].size() < index + 1)
          Edef[entindex].resize(index + 1, INVALID_BULK);
        Edef[entindex][index] = value;
      }
      if (key == "INCR") {
        if (DefRate[entindex].size() < index + 1)
          DefRate[entindex].resize(index + 1, INVALID_RATE);
        DefRate[entindex][index] = value;
      }

      if (key == "LAMBDA") {
        if (Elam[entindex].size() < index + 1)
          Elam[entindex].resize(index + 1, LAMBDA_DEFAULT);
        Elam[entindex][index] = value;
      }
    }
    if (notifier == "M")
      if (key == "STEP") {
        if (Step[entindex].size() < index + 1)
          Step[entindex].resize(index + 1, MC_INVALID);
        Step[entindex][index] = value;
      }
  
  }

  hfile.close();
  return true;
}

struct Simulation;
struct LogReport;
#include "mc_head.h"

struct LogReport {
    bool Start(string fname, int tfreq, Simulation *tsim, bool textra = false) {
      freq = tfreq;
      if (tfreq < 0)
        return false;
      // Renamed if another file exists with same name
      if (fs::exists(fname)){
        try {
            fs::rename(fname, fname + "_OLD");
            std::cout << "Old " << fname << " file found! Renamed to " 
                      << fname + "_OLD" << std::endl;
        } catch (const fs::filesystem_error& e) {
            std::cerr << "Error renaming file: " << e.what() << std::endl;
        }
      };
      
      fhandle.open(fname, ofstream::out | ofstream::app);
      sim = tsim;
      counter = 1;
      extra = textra;
      return true;
    }
    bool Tick();
    bool Stop() {
      fhandle.close();
      return true;
    }
    std::chrono::duration<double> duration_time;     // Track time
    std::chrono::time_point<std::chrono::high_resolution_clock> track_time;  // Updates time everytime Logger header gets triggered
    ~LogReport() { fhandle.close(); }

  protected:
    bool extra;
    ofstream fhandle;
    Simulation *sim;
    int freq;
    unsigned long int counter;
};

struct Simulation {
    Simulation() {
      cd.n = &n;
      id.SetNB(&n);
      interaction = NULL;
      Remesher = 0;
    }
    bool AddEntity(Entity *ent); // Can be refactured further most easily.
                                // Relevant interfaces are Propertied,
                                // CollidableCollection, Some Energy Interface.
    vector<Entity *> Entities;
    vector< vector <MCMove * > > Moves; // Moves for entities.
    MCMove *Remesher;
    InteractionFactory *interaction; //
    Neighborlist n;
    CollisionDetection cd;
    InteractionEngine id;
    bool SetUp(SimulationSetup &);
    bool Init(void);
    int Run(void);
    vector<double> *GetDefaults(int entindex=0);
  protected:
    double LocalEnergy(int node, int depth);
    SimulationSetup thesim;
    LogReport logger;
};

bool LogReport::Tick() {
  if (freq < 0)
    return false;
  
    // Prints the header every 30 lines for ease of parsing the logs.
  if (counter % (30*freq) == 1) {
    // fhandle << "# Step\t Int. "
    //           "Mean Curv. \tCorrection\t After Correctn"

    
    fhandle << "#Edges" << std::setw(10) << "Step" << std::setw(20) << "Total_E"
    << std::setw(22) << "T_Area" << std::setw(22) << "T_Vol" << std::setw(22) << "T_MeanCurv" 
    << std::setw(14) << "V0=Red_Vol" << std::setw(22) << "Constrain_E"
    << std::setw(14) << "G1_Diagno" 
    << std::setw(10) << "Step" << std::setw(22) << "Extraterms" 
    << std::setw(22) << "Interatn_E";
    
    // Set up time!
    auto now = std::chrono::high_resolution_clock::now();
    duration_time = now - track_time;
    track_time = now;
    if (counter != 1)
      fhandle << "\t| Time_per_1Ksteps- " << duration_time.count()*1000/(30 * freq) << " sec;\t";
    else
      fhandle << ORGANL_VERSION;
    
    fhandle << "\n";
    // fhandle << "#Edges\t Step\t Total E\t Area \t \t Volume\t \t Int_MCurv\t"
    //            "V0=Red_Vol\t Const. E\t"      // Area_cal\t Vol_cal\t Curv_cal\t"
    //            "Const.E- A\t Const.E- V\t Const.E- M\t"
    //            "CE_noCorrtn\t CE_correctn\t G1 Diag\t"
    //            "Step\t Extraterms\t CorrectnTerm \t"
    //            "[Labeled Extra Terms]"
    // << endl;
  }
  
  if (counter % freq == 0) {
    double v[3];
    for (int j = 0; j != sim->Entities.size(); j++) {
      // Cast to Membrane to reach vertex properties (Entity doesn't expose them)
      auto *mem = static_cast<Membrane *>(sim->Entities[0]);
      fhandle << std::setw(6) << mem->vertp.theProps.size() << std::setw(10) << counter;     // EdgeNo; StepNo
      fhandle << std::setw(20) << std::scientific << std::setprecision(8) <<sim->Entities[j]->TotalEnergy(1) << std::setprecision(8);    // Total E
      if (sim->Entities[j]->props.HasProp("MembG")) {
        for (int k = 0; k != 3; k++) {
          v[k] = *(sim->Entities[j]->props.GetProperty("MembG", k, false).content);
          fhandle << std::setw(22) << v[k];
        }
          fhandle << std::defaultfloat << std::setw(14) << setprecision(8) << 6 * v[1] * pow(v[0], -3. / 2.) * sqrt(M_PI);  // V0= Reduced Volume
      }
      fhandle << std::setw(22) << std::scientific << setprecision(8) << sim->Entities[j]->TotalEnergy(2);    // Constraint Energy
     
      // // --------- START Curvature correction in Contraint Energy ---
      // double D = 0.0;
      
      // // for (auto k = 0; k < 3; k++) {
      // //   // D = 0.5 * sim->Entities[j]->MembE.lambdas[k];
      // //   // v[k] -= sim->Entities[j]->MembE.defaults[k];
      // //   fhandle << "0.0\t";
      // // }

      // const double Try_correction = sim->Entities[j]->TotalEnergy(7);

      // fhandle << D * (v[2] - Try_correction) * (v[2] - Try_correction) << "\t"  // Curv Constraint E without correction
      //         << D * (2 * (v[2] - Try_correction) * Try_correction + Try_correction * Try_correction) << "\t"; // Correction part of Curv Constraint E
      // // --------- END Curvature correction in Contraint Energy ---
      
      fhandle << std::defaultfloat << std::setw(14) << setprecision(8) << G1Diagnostic((Membrane*)sim->Entities[j]);    // G1 Diagnostics
      fhandle << std::setw(10) << counter;                           // Steps
      fhandle  << setprecision(8) << std::setw(22) << std::scientific << sim->Entities[j]->TotalEnergy(6);  // Extraterm
      // fhandle << Try_correction << " \t ";  // Try_Correction
      if (sim->interaction!=NULL) {
        fhandle << std::setw(22) << sim->id.TotalInteractionEnergy() << std::defaultfloat; 
      }


    }
    fhandle << "\tDEF\t";
    vector<double> *Edef = sim->GetDefaults();
    for (int l = 0; l != Edef->size(); l++)
      fhandle << l << " " << Edef->at(l) << "\t ";
    fhandle << endl;
  }
  counter++;
  return true;
}

bool Simulation::Init() {
  if(interaction!=NULL) n.setInteractionFactory(interaction);
  for (int i = 0; i != Entities.size(); i++)
    Entities[i]->ReadyToRun();
  //  for (int i=0;i!=Entities.size();i++) Entities[i]->ReadyToRun();
  n.createNearestNeighborList(thesim.getNeighborhoodRadius());
  logger.Start(thesim.getReportFile(), thesim.getReportFreq(), this, true);
  for (int j = 0; j !=Entities.size(); j++)
  {
    if(thesim.Step.size()<=j) thesim.Step.resize(Entities.size());
        thesim.Step[j].resize(Moves[j].size(), MC_INVALID);
  for (int i = 0; i != thesim.Step[j].size(); i++) {
    Moves[j][i]->Beta = thesim.getBeta();
    if (thesim.Step[j][i] != MC_INVALID)
      Moves[j][i]->maxstepsz = thesim.Step[j][i];
      Moves[j][i]->setEntity(j,this);
    cout << "MOVE " << i << " STEP " << Moves[j][i]->maxstepsz << endl; // FIXME We should associate Moves with Entitites more tightly.
  }
  }
  return true;
}
/**
 * This is the main simulation loop
 **/
int Simulation::Run() {

  for (int i = 1; i <= thesim.getNumberOfMonteCarloSteps(); i++) {
        
    if (i % thesim.getRefreshNeighborsFrequency() == 0) {
      n.createNearestNeighborList(thesim.getNeighborhoodRadius());
      if(interaction!=NULL) id.TotalInteractionEnergy(true); // Initialize interaction energies.
      cout << "COLL" << thesim.getNeighborhoodRadius() << endl;
    }
    if (thesim.getRateFrequency() != -1)
      if (i % thesim.getRateFrequency() == 0) {
           

        cout << "Def Update" << endl;
        int k = 0;
        for(int j=0;j!=Entities.size();j++)
        {
        double l = thesim.getRate(k,j);
        while (l != 0) {
          if (l != INVALID_RATE)
            thesim.Edef[j][k] += l;
          k++;
          l = thesim.getRate(k,j);
        }
        if (k != 0) {
          for (int l = 0; l != k; l++)
            thesim.SetDef(l, thesim.Edef[j][l]);
        }
        }
    
    cout << "\n\n UPDATING TRIANGLE A0 VALUES \n\n" << endl;
    for(int j=0; j < Entities.size(); j++) {
      // check if the entity has membrane properties
      if(Entities[j]->props.HasProp("MembG")) {
        // Debugging output
        cout << "MembG property found. " << endl;
        Membrane* membrane = dynamic_cast<Membrane*>(Entities[j]);
        if(membrane) {
          // cout << "Dynamic cast successful for Entity. " << j << endl;
          bool updateSuccess = membrane->updateTriangleA0(0.0);
          if(updateSuccess) {
            cout << "Successfully updated A0 values for Entity. " << j << endl;
          } else {
            cout << "Failed to update A0 values for Entity. " << j << endl;
          }
        } else {
          cout << "ERROR: Entity has MembG property but is not a Membrane class. " << endl;
        }
      } else {
        cout << "Entity is not a Membrane => skipping A0 update. " << endl;

      }
    }
  }

    if (thesim.getRemeshingSession() != -1)
      if (i % thesim.getRemeshingSession() == 0) {
        cout << "- REMESHING Start" << endl;
        for (int rmsh = 0; rmsh != thesim.getRemeshingIterations(); rmsh++) {
         
          if (Remesher == NULL)
            cout << "Cannot Remesh - Set Remesher First!" << endl;

          else
          for (int k = 0; k != Entities.size(); k++)
          {
            int cycle2 = 1; 
                Remesher->setEntity(k,this);
                  Remesher->Reset(this);
                  int cycle=1;
           // while (cycle2 > 0) {
            
              cycle2 = Remesher->CreateParallelPlan(this,k);
            Remesher->ExecuteMoves(this);
            n.createNearestNeighborList(thesim.getNeighborhoodRadius()); // NB Update after remeshing
            if(interaction!=NULL) id.TotalInteractionEnergy(true);
            
          for (int j = 0; j < Moves.size(); j++) 
          {
            //         int cprev=0;
            if(cycle==1)
            Moves[k][j]->Reset(this);

            while (cycle > 0) {
              cycle =
                  (Moves[k][j])->CreateParallelPlan(this,k); //->BuildParralelPlan();
              //  cout << "cycle" << cycle << "j " << endl;
              double ratio = Moves[k][j]->ExecuteMoves(this);
            } // Full move
              // cout << "MOVE " << j << " CYCLE " << cycle << " STEPSIZE NOW "
              //      << Moves[j]->maxstepsz << endl;
            
          }
          
        
         cout << "REMESH CYCLE " << rmsh << endl;
     
                
            } // Initialize interaction energies.
        // cout << "COLL" << thesim.getNeighborhoodRadius() << endl;
          
        }
        cout << "- REMESHING End" << endl;
   
      }
    logger.Tick();
    if (i % thesim.getOutputFrequency() == 0 or i ==1) {
         cout << "\nIterNo " << i << endl; 
      for (int j = 0; j != Entities.size(); j++) {
        // FIXME: Needs to be generalized, completed obviously.
        cout << "\tEnergy: " << Entities[j]->TotalEnergy(1) << endl;
        cout << "REAL Energy: " << Entities[j]->TotalEnergy(0) << endl;
        
        // write out files
        string str;
        stringstream ss, rs;
        ss << "output/prog" << j << "_" << i << ".vtu";
        ss >> str;
        Entities[j]->WriteVtu(str, true);
        // rs << "output/restart" << j << "_" << i << ".obj";
        // rs >> str;
        // Entities[j]->SaveToFile(str); 
        
        if(Entities[j]->props.HasProp("MembG"))
        { // Its a Membrane: Do membrane stuff 
        vector<int>*dp= ((Membrane*) Entities[j])->getDeepPropInd();
        if(dp->size()>0) Entities[j]->SumStored("Area");
       //  Property &mmb=
         Entities[j]->props.GetProperty("MembG", 0, true);
        // cout << "Actual Area " << *mmb.content << endl;
        if(dp->size()>1) Entities[j]->SumStored("Volume");
        Entities[j]->props.GetProperty("MembG", 1, true);
        //cout << "Actual Volume " << *mmb.content << endl;
        if(dp->size()==3) Entities[j]->SumStored("Curvature");
        Entities[j]->props.GetProperty("MembG", 2, true);
        cout << "Constraint: ";
        cout << Entities[j]->TotalEnergy(2) << endl;
        cout << "Boundary and Extra Terms: ";
        cout << Entities[j]->TotalEnergy(5) << endl;
       
        cout << "Defaults: " << endl;
        for (int l = 0; l != thesim.Edef.size(); l++)
          cout << l << " " << thesim.Edef[j][l] << endl;
        cout << "G! Diagnostic: " << G1Diagnostic((Membrane*)Entities[j]) << endl;
        }
      }
       if(interaction!=NULL)
        {
          cout << "Through Space Interactions (Stored) : " << id.TotalInteractionEnergy()<< endl;
          cout << "Through Space Interactions : " << id.TotalInteractionEnergy(true)<< endl;
        }
    }
    for (int k= 0; k< Entities.size();k++)
    {
     for (int j = 0; j < Moves[k].size(); j++) {
      double ratio;
      //         int cprev=0;
      int cycle = 1;
      while (cycle > 0) {
        cycle = (Moves[k][j])->CreateParallelPlan(this,k); //->BuildParralelPlan();
        if (cycle == 1)
          ratio = (Moves[k][j])->ExecuteMoves(this);
        else
          Moves[k][j]->ExecuteMoves(this);
      }
      if (i < thesim.getAutoTuneLimit()) {
        if (Moves[k][j]->prop != "Normal") {

          if (ratio < 0.25)
            Moves[k][j]->maxstepsz *= 0.95;
          if (ratio > 0.4)
            Moves[k][j]->maxstepsz *= 1.05;
        }
        cout << k <<" MOVE " << j << " ACCEPTANCE " << ratio << " STEPSIZE NOW "
             << Moves[k][j]->maxstepsz << endl;
        }
        Moves[k][j]->Reset(this); //Does this help ?
      }
    }
  }
  return 0;
}
vector<double> *Simulation::GetDefaults(int entindex) { return &thesim.Edef[entindex]; }


bool Simulation::SetUp(SimulationSetup &stp) {
  thesim = stp;
  // Build the Neighbor List

  return true;
}

bool Simulation::AddEntity(Entity *ent) {
  // Add Entity
  Entities.push_back(ent);
  // Insert Neighbors.
  vector<Neighbor *> nbadd;
  ent->exposeNeighbors(nbadd);
  (n.col).insert((n.col).end(), nbadd.begin(), nbadd.end());
  indexlist parents(nbadd.size());
  indexlist parents_ent(nbadd.size());
  for (int i = 0; i != parents.size(); i++) {
    parents[i] = i;
    parents_ent[i] = Entities.size() - 1;
  }
  n.parent_index.insert(n.parent_index.end(), parents.begin(), parents.end());
  n.parent_entity.insert(n.parent_entity.end(), parents_ent.begin(),
                         parents_ent.end());
  return true;
}
