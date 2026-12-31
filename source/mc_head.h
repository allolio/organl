#define COMPLETE_LAMBDA -1
#define NO_LIMIT -1
#define MC_STEP_REPEAT_LIMIT 1

static thread_local std::mt19937 gen;

class MCMove
{
public:
    MCMove()
    {
    std::random_device rd;  //Will be used to obtain a seed for the random number engine
    gen.seed(rd()); //Standard mersenne_twister_engine seeded with rd()
    llim=NO_LIMIT;
    hlim=NO_LIMIT;
    prop="UNDEFINED";
    kpenal=500;
    cycle=-1;
    Beta=1.0;
    par=NULL;
    offset=0;
    }
    bool setEntity(int ent, Simulation* sim);
    virtual bool CheckEntitySupportsMove(Entity *ent);
    virtual int CreateParallelPlan(Simulation *sim, int entity=0);
    virtual double ExecuteMoves(Simulation *sim)=0;
    virtual bool Reset(Simulation *sim);
    int numMoves;
    double maxstepsz;
    double llim;
    double hlim;
    double Beta;
  int offset; // Neighborlist Offset //HACK 
        string prop;
protected:
    double kpenal;
    set <int> busynodes;
    set <int> interacting;
    vector <Property *> modprop;
    deque <indexlist> modnodes; 
    void GenNewP(ttype *oldp, ttype *newp, int szprop);
    bool AcceptMove(double deltaE);
    bool TestReservation(indexlist &reservation);
    bool WriteReservation(Property *p, indexlist &reservation,indexlist *ipartners=NULL);
    bool BuildReservation(Property *p, Simulation *sim, indexlist &reservation, indexlist *ipartners=NULL);
    bool allowNormal(NTriangle *nt, triple *norm, triple *nOld);
    double edgePenalty(NTriangle *n);
    bool allowAngle(NTriangle* nagata);
    double tryFrac;
    vector <vector < Property*> > cyclemp;
    vector < deque <indexlist > > cyclemnd;
    int cycle;
    Membrane *par; // One Move one Entity
  
};
