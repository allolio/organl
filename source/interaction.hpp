#pragma once
//#include "collide_nb.hpp"

class Neighbor;
class Neighborlist;
class Interaction
{
public:
    Interaction(){e_store=0;e_try=0;}
    virtual void update() =0;
    virtual double evaluate(bool tr=true) = 0;
    double read(){ return e_store;}
    void store(){ e_store=e_try; }
    double get_store(){return e_store;}
    int partner1;
    int partner2;
protected:
    double e_store;
    double e_try;
};

class InteractionFactory
{
public:
    Interaction* Interact(Neighbor *n1, Neighbor *n2);
    bool LoadInteractionTable(string filename);
private:
    vector <vector <double> > itable;
};



class InteractionEngine
{
public:
    InteractionEngine(){return;}
    InteractionEngine(Neighborlist *nb)
    {
        n=nb;
    }
    void SetNB(Neighborlist *nb)
    {
        n=nb;
    }
public:
    void UpdateInteractions( int index );
    double InteractionEnergy( int index);
    double GetStored( int index);
    void SaveInteraction( int index);
    double TotalInteractionEnergy(bool recompute=false);
 
private:
    Neighborlist *n;
    
};


