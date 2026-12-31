// In order to add new interaction potentials do the following:
// 1. Add a #define Int_type in the list below.
// 2. Add the case statement in InteractionFactory::Interact
// 3. Create a derived class of Interaction that does your interaction.
// 4. Use `interaction.txt` to transfer parameters.
// 5. Mark faces in `props.txt` using format:
//      - [face_id] Interacting [0 or 1]  (turn on/off interaction)
//      - [face_id] Int_type    [number]  (from #define list below)
//      - [face_id] Int_id      [number]  (to take parameters from interaction.txt)

// Int_type in props.txt
#define INTERACTION_FFLJ 1
#define INTERACTION_SLJ 2
#define INTERACTION_GENS 10
#define INTERACTION_GENLIPS 11
#define INTERACTION_DBYS 3
#define INTERACTION_DBYSR9 12

class FFLJInteraction: public Interaction // This is a dummy potential, but might be usable for fast purposes.
{
public:
    FFLJInteraction(NTriangle *n1, NTriangle *n2)
    {
        nt1=n1;
        nt2=n2;
        eps=1;
        sig=1;
    }
    void update() // Can be used to modify or read out NT values
    {} // Do nothing
    void set_param(double P[4])
    { eps=sqrt(P[0]*P[2]);
      sig=(P[1]+P[3])*0.5; // Lorentz Berthelot
    }
    double evaluate(bool tr=true)
    {
     // cout << "INTERACTION EVAL" << endl;
     // DUMMY LJ Interaction   
      double energy=0;
      double s2=(sig*sig);
      double s6=s2*s2*s2;
      double r6;
   //   for(int i=0;i!=3;i++)
  //    {
    //    for(int i=0;i!=3;i++)
     // {
          double r = (nt1->eval(0,0)-nt2->eval(0,0)).abs();
          // DUMMY BS
          r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          
          r=(nt1->eval(0,0)-nt2->eval(0,1)).abs();
          r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          
          r=(nt1->eval(0,0)-nt2->eval(1,1)).abs();
          r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          
          r=(nt1->eval(0,1)-nt2->eval(0,0)).abs();
                    r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          

          r=(nt1->eval(0,1)-nt2->eval(0,1)).abs();
                    r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          

          r=(nt1->eval(0,1)-nt2->eval(1,1)).abs();
                    r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          

          r=(nt1->eval(1,1)-nt2->eval(0,0)).abs();
                    r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          

          r=(nt1->eval(1,1)-nt2->eval(0,1)).abs();
                    r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          

          r=(nt1->eval(1,1)-nt2->eval(1,1)).abs();
                            r6=(r*r*r*r*r*r);
          energy+=4.*eps*((s6/r6)*(s6/r6)-s6/r6);          
      //  if(!tr)  cout << "energy " << energy << endl;
     // }
          if(tr) e_try=energy;
          else e_store=energy;
          return energy;
    }
    

protected:
   NTriangle *nt1;
   NTriangle *nt2;
   double eps,sig;
   //double eps1,sig1;
};
typedef TFunctDouble<double> FunctPair; 
typedef TFacePairIntegrator<double> FaceIntPair;

class GenericSurfaceInteraction : public Interaction // This is a dummy potential that shows how to implement surface double integration
{
public: 
  GenericSurfaceInteraction(NTriangle *nt1, NTriangle *nt2)
  {
    n1=nt1; n2=nt2;
  }
  void update()
  {}
  class DoubleSInt : public FunctPair
  {
  public:
    DoubleSInt(NTriangle *nt1, NTriangle *nt2)
    {
     n1=nt1; n2=nt2; 
    }
    double doit(double eta,double xi, double eta2, double xi2)
    {
      double da1=(n1->x_eta(eta, xi) % n1->x_xi(eta, xi)).abs();
      double da2=(n2->x_eta(eta2, xi2) % n2->x_xi(eta2, xi2)).abs();
      return da1*da2;  
    }
  private:
    NTriangle *n1;
    NTriangle *n2;
  };
   double evaluate(bool tr=true)
  { DoubleSInt dsint(n1,n2);
    double energy=fi.Gauss7Point(&dsint);
        if(tr) e_try=energy;
          else e_store=energy;
          return energy;
  }
protected:
  FaceIntPair fi;
  NTriangle *n1;
  NTriangle *n2;
  double eps,sig;
};

class SurfaceLJInteraction : public Interaction // This is a through space Lennard Jones potential.
{
public: 
  SurfaceLJInteraction(NTriangle *nt1, NTriangle *nt2)
  {
    n1=nt1; n2=nt2;
  }
  ~SurfaceLJInteraction()
  {
    delete dsint;
  }
  void update()
  {}
  class DoubleSInt : public FunctPair
  {
  public:
    DoubleSInt(NTriangle *nt1, NTriangle *nt2,double s, double e)
    {
     n1=nt1; n2=nt2; s2=s; eps=e; s6=s2*s2*s2;
    }
    double doit(double eta,double xi, double eta2, double xi2)
    {
      double r=(n1->eval(eta,xi)-n2->eval(eta2,xi2)).abs();
      double r6=r*r*r*r*r*r;
      double da1=(n1->x_eta(eta, xi) % n1->x_xi(eta, xi)).abs();
      double da2=(n2->x_eta(eta2, xi2) % n2->x_xi(eta2, xi2)).abs();
      return da1*da2*4.*eps*((s6*s6)/(r6*r6)-s6/r6);
    }
  private:
    NTriangle *n1;
    NTriangle *n2;
    double s2;
    double s6;
    double eps;
  };
   double evaluate(bool tr=true)
  { 
    double energy=fi.Gauss7Point(dsint);
        if(tr) e_try=energy;
          else e_store=energy;
          return energy;
  }
      void set_param(double P[4])
    { eps=sqrt(P[0]*P[2]);
      sig=(P[1]+P[3])*0.5; // Lorentz Berthelot
      dsint = new DoubleSInt(n1,n2,sig*sig,eps);
    }
    
protected:
  FaceIntPair fi;
  NTriangle *n1;
  NTriangle *n2;
  double eps;
  double sig;
  DoubleSInt *dsint;
};

bool InteractionFactory::LoadInteractionTable(string filename)
{
  ifstream hfile;
  hfile.open(filename.c_str());
  if (hfile.fail())
    return false;
  string current;
  while (!hfile.eof()) {
    vector<string> line;
    getline(hfile, current);
    int htokens = Tokenize(current, &line, " \t\r");
    
    // Make commenting  possible
    if ((htokens < 2) or (line[0].find("#") != std::string::npos))
      continue;
    unsigned int index=atoi(line[0].c_str());
    if(itable.size()<=index) itable.resize(index+1);
    itable[index].resize(line.size()-1);
    for(int i=1;i!=line.size();i++)
    {
        itable[index][i-1]=atof(line[i].c_str()); 
    }
  }
  return true;
}
// Not yet implemented.
class GenericLipidSurface : public Interaction
{
public: 
  GenericLipidSurface(NTriangle *nt1, NTriangle *nt2)
  {
    n1=nt1; n2=nt2; dead=true;
      // Determine if up or down.
     triple normal1=n1->normal(0.667, 0.333);
     triple normal2=n2->normal(0.667, 0.333);
     triple r1=n1->eval(0.667, 0.333);
     triple r2=n2->eval(0.667, 0.333);
     
     if(normal1*normal2 < 0)     
     {
     if(((r1+(normal1*0.01))-r2).abs() < (r1-r2).abs())  
     { // Equal Sign. // Both up!
       updown[0]=true; updown[1]=true;
       charge1=n1->GetProperty("Charge");
       charge2=n2->GetProperty("Charge");
     }
     else 
     {
       updown[0]=false; updown[1]=false;
       charge1=n1->GetProperty("_Charge");
       charge2=n2->GetProperty("_Charge");
     }
     }
     else // Opposite Sign
     {
        if(((r1+(normal1*0.01))-r2).abs() < (r1-r2).abs())  
        { // first up}  
          updown[0]=true; updown[1]=false;
          charge1=n1->GetProperty("Charge");
          charge2=n2->GetProperty("_Charge");
        }
          updown[0]=false; updown[1]=true;
          charge1=n1->GetProperty("_Charge");
          charge2=n2->GetProperty("Charge");
     }
    if(charge1*charge2!=0) dead=false;
  }
  ~GenericLipidSurface()
  {
    delete dsint;
  }
  void update()
  {
    if(updown[0]) charge1=n1->GetProperty("Charge");
      else charge1=n1->GetProperty("_Charge");
    if(updown[1]) charge2=n2->GetProperty("Charge");
       else charge2=n2->GetProperty("_Charge"); 
    dsint->setCharge(charge1,charge2);
  }
  bool dead;
  class DoubleSInt : public FunctPair
  {
  public:
    DoubleSInt(NTriangle *nt1, NTriangle *nt2,double esr, double chrge1, double chage2)
    {
     n1=nt1; n2=nt2; 
     charge1=chrge1;charge2=chage2; epsr=esr; 
    }
    double doit(double eta,double xi, double eta2, double xi2)
    {
      double r=(n1->eval(eta,xi)-n2->eval(eta2,xi2)).abs();
      triple da1=(n1->x_eta(eta, xi) % n1->x_xi(eta, xi));
      triple da2=(n2->x_eta(eta2, xi2) % n2->x_xi(eta2, xi2));
      return charge1*charge2/(r*epsr);
    }
    void setCharge(double c1, double c2)
    {
      charge1=c1;
      charge2=c2;
    }
  private:
    NTriangle *n1;
    NTriangle *n2;
    double charge1;
    double charge2;double epsr;
  };
   double evaluate(bool tr=true)
  { 
    double energy=0;
      if(charge1!=0 and charge2!=0)  
      { energy=fi.Gauss7Point(dsint);
        if(tr) e_try=energy;
          else e_store=energy;}
          return energy;
  }
      void set_param(double P)
    { 
      epsr=P;
      dsint = new DoubleSInt(n1,n2, epsr, charge1, charge2);
    }
    
protected:
  double charge1;
  double charge2;
  FaceIntPair fi;
  NTriangle *n1;
  NTriangle *n2;
  DoubleSInt *dsint;
  double epsr;
  bool updown[2];
};


/**
 * @brief Mix of Debye screening potential Energy when NO R9
 * and Lennerd Jones potential in presence of R9.
 * 
 * @details Charge density calculated from the area of the triangle,
 * and NOT distinguished for R9's area coverage.
 */
class DebyePotentialR9Attract : public Interaction
{
public: 
  DebyePotentialR9Attract(NTriangle *nt1, NTriangle *nt2)
  {
    n1=nt1; n2=nt2; dead=true; bool hasr9=false;
    int r91=0; int r92=0;
      // Determine if up or down.
     triple normal1=n1->normal(0.667, 0.333);
     triple normal2=n2->normal(0.667, 0.333);
     triple r1=n1->eval(0.667, 0.333);
     triple r2=n2->eval(0.667, 0.333);
     double area1 = n1->GetProperty("Try_Area");
     double area2 = n2->GetProperty("Try_Area");
     if(normal1*normal2 < 0)     
     {
     if(((r1+(normal1*0.01))-r2).abs() < (r1-r2).abs())  
     { // Equal Sign. // Both up!
       updown[0]=true; updown[1]=true;
       chargeDensity1=n1->GetProperty("Charge") / area1;
       chargeDensity2=n2->GetProperty("Charge") / area2;
       r91=n1->GetProperty("R9");
       r92=n2->GetProperty("R9");
     }
     else 
     {
       updown[0]=false; updown[1]=false;
       chargeDensity1=n1->GetProperty("_Charge") / area1;
       chargeDensity2=n2->GetProperty("_Charge") / area2;
       r91=n1->GetProperty("_R9");
       r92=n2->GetProperty("_R9");
     }
     }
     else // Opposite Sign
     {
        if(((r1+(normal1*0.01))-r2).abs() < (r1-r2).abs())  
        { // first up}  
          updown[0]=true; updown[1]=false;
          chargeDensity1=n1->GetProperty("Charge") / area1;
          chargeDensity2=n2->GetProperty("_Charge") / area2;
          r91=n1->GetProperty("R9");
          r92=n2->GetProperty("_R9");
        }
          updown[0]=false; updown[1]=true;
          chargeDensity1=n1->GetProperty("_Charge") / area1;
          chargeDensity2=n2->GetProperty("Charge") / area2;
          r91=n1->GetProperty("_R9");
          r92=n2->GetProperty("R9");

     }
    if(chargeDensity1*chargeDensity2!=0) dead=false;
    hasr9=false;
    if(r91*r92!=0) {dead=false;hasr9=true;}
  }
  ~DebyePotentialR9Attract()
  {
    delete dsint;
  }
  void update()
  {
    int r91,r92;
    double area1 = n1->GetProperty("Try_Area");
    double area2 = n2->GetProperty("Try_Area");
    if(updown[0]) { chargeDensity1=n1->GetProperty("Charge") / area1; r91=n1->GetProperty("R9");}
      else {chargeDensity1=n1->GetProperty("_Charge") / area1; r91=n1->GetProperty("_R9");}
    if(updown[1]) { chargeDensity2=n2->GetProperty("Charge") / area2; r92=n2->GetProperty("R9");}
       else {chargeDensity2=n2->GetProperty("_Charge") / area2; r92=n2->GetProperty("_R9");} 
    dsint->setCharge(chargeDensity1,chargeDensity2);
    if(r91*r92!=0) dsint->setR9(true);
        else dsint->setR9(false);
  }
  bool dead;
  class DoubleSInt : public FunctPair
  {
  public:
    DoubleSInt(NTriangle *nt1, NTriangle *nt2,double esr, double chrgeDen1, double chrgeDen2, double ep,double sig, double ldb)
    {
     n1=nt1; n2=nt2; 
     chargeDensity1=chrgeDen1;
     chargeDensity2=chrgeDen2;
     epsr=esr; hasr9=false; ldeb=ldb; sigma=sig; ep=eps;
    }
    double doit(double eta,double xi, double eta2, double xi2)
    {
      double r=(n1->eval(eta,xi)-n2->eval(eta2,xi2)).abs();
      double da1=(n1->x_eta(eta, xi) % n1->x_xi(eta, xi)).abs();
      double da2=(n2->x_eta(eta2, xi2) % n2->x_xi(eta2, xi2)).abs();
      if(!hasr9) 
        return prefac*chargeDensity1*chargeDensity2/(r*epsr)*da1*da2*exp(-r/ldeb);
      double r6=r*r*r*r*r*r;
      return da1*da2*4.*eps*(sigma*sigma/(r6*r6)-sigma/r6);
    }
    void setCharge(double c1, double c2)
    {
      chargeDensity1=c1;
      chargeDensity2=c2;
    }
    void setR9(bool hr9)
    {hasr9=hr9;}
  private:
    NTriangle *n1;
    NTriangle *n2;
    double chargeDensity1;
    double chargeDensity2;double epsr;
    double eps; double sigma; 
    double ldeb;
    bool hasr9;
    const double prefac=55.70031559; // e²/4*pi/e0/kT/1e-9 nm T=300 K
  };
   double evaluate(bool tr=true)
  { 
    double energy=0;
      if(chargeDensity1!=0 and chargeDensity2!=0)  
      { energy=fi.Gauss7Point(dsint);
        if(tr) e_try=energy;
          else e_store=energy;}
          return energy;
  }
      void set_param(double *P)
    { 
      epsr=P[0]; 
      dsint = new DoubleSInt(n1,n2, epsr, chargeDensity1, chargeDensity2,P[1],pow(P[2],6),P[3]);
      dsint->setR9(hasr9);
    }
    
protected:
  double chargeDensity1;
  double chargeDensity2;
  FaceIntPair fi;
  NTriangle *n1;
  NTriangle *n2;
  DoubleSInt *dsint;
  double epsr;
  bool updown[2];
  bool hasr9;
};

Interaction* InteractionFactory::Interact(Neighbor* n1, Neighbor* n2)
{
  //  cout << "TRYING TO INTERACT" << endl;
    Interaction *i=NULL;
    switch(n1->type)
    {
        case INTERACTION_FFLJ:
            if(n2->type==INTERACTION_FFLJ)
            {
                i=new FFLJInteraction((NTriangle*) n1, (NTriangle*) n2);
                double P[4];
                P[0]=itable[n1->table_id][0];
                P[1]=itable[n1->table_id][1];
                P[2]=itable[n2->table_id][0];
                P[3]=itable[n2->table_id][1];
                ((FFLJInteraction *)i)->set_param(P);
    //            cout << "INTERACTED" << endl;
                return i;
            }
      case INTERACTION_GENS:
            if(n2->type==INTERACTION_GENS)
            {
               if(n1->table_id==n2->table_id) return NULL;
               i=new GenericSurfaceInteraction((NTriangle*) n1, (NTriangle*) n2);
                 return i;
            }
      case INTERACTION_GENLIPS:
           {  
              i=new GenericLipidSurface((NTriangle*) n1, (NTriangle*) n2);
              ((GenericLipidSurface*)i)->set_param(itable[n1->table_id][0]);
              if(((GenericLipidSurface*)i)->dead) {delete i; i=NULL;}
              return i;
           }
      case INTERACTION_DBYSR9:
           {  
              i=new DebyePotentialR9Attract((NTriangle*) n1, (NTriangle*) n2);
                double P[4];
                P[0]=itable[n1->table_id][0]; // We will assume both faces have the same table_id.
                P[1]=itable[n1->table_id][1];
                P[2]=itable[n1->table_id][2];
                P[3]=itable[n1->table_id][3];
                ((DebyePotentialR9Attract *)i)->set_param(P);
                if(((DebyePotentialR9Attract*)i)->dead) {delete i; i=NULL;}
              return i;
           }
      case INTERACTION_SLJ:
            if(n2->type==INTERACTION_SLJ)
            {
               if(n1->table_id==n2->table_id) return NULL;
               i=new SurfaceLJInteraction((NTriangle*) n1, (NTriangle*) n2);
                double P[4];
                P[0]=itable[n1->table_id][0];
                P[1]=itable[n1->table_id][1];
                P[2]=itable[n2->table_id][0];
                P[3]=itable[n2->table_id][1]; 
                ((SurfaceLJInteraction *)i)->set_param(P);
                return i;
            }
    }   
    i=NULL;
        cout << "FAIL TO INTERACT: Interaction Potential not found" << endl;

    return i;
}
