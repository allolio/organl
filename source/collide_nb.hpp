#pragma once

#include "collision.hpp"
#include "interaction.hpp"
//#include "config_ng.hpp"
#define INTERACTION_TYPE_INVALID -1
class Interaction;
class InteractionFactory;
class Neighbor
{
public:
    Neighbor(){szBounds=4;node_id=-1; interacting=false; type=INTERACTION_TYPE_INVALID;}
    virtual bool getbound(vector<triple*> *bounds) =0;
    int szBounds;
    int node_id;
    bool interacting;
    int type;
    int table_id;
};

class NeighborCollection
{
public:
    virtual bool exposeNeighbors(vector<Neighbor*> &col)=0;
};


class Neighborlist
{
public:
        Neighborlist() {col.clear();dsq.clear();neighbors.clear(); inter.clear(); ifa=NULL;}
        void createNearestNeighborList(double radius);       
        vector<indexlist> neighbors;        // list of neighbor objects
        indexlist parent_index;        // number inside parent entity
        indexlist parent_entity;        // owning parent entity
        vector< vector <double> > dsq; // Distance squared to neighbors for Energy cutoffs
        deque<Neighbor *> col; // Imagine Face/Ion or Face RandomObject Neighbors;
        vector< deque<Interaction *> > inter;
        void setInteractionFactory(InteractionFactory *ifac);
        //deque<Collidable *> colB;
private:
        InteractionFactory *ifa;
        
};

void Neighborlist::setInteractionFactory(InteractionFactory *ifac)
{
    ifa=ifac;
}

void Neighborlist::createNearestNeighborList(double radius)
{
    /**
     * Given a radius, this function will create for each Collidable (face) a list of faces within the neighborhood of this radius.
     *
     * To evaluate the distance we use the coordinates of face vertices and set of points inside the curved face
     * (in case the face is highly curved this point can have a significant distace from the vertices)
     *
     * This function is used for collision detection. The collision is than checked only between the neighbors and
     * does not need to be checked for all pairs of faces.
     */

    double r = radius;
 /*   if (radius <= 0)
    {
        r = 5*sqrt(TotalArea()/fv->faces.size());
    }
*/
    // Destroy stale stale interactions.
    list<Interaction*> killbuf;
    for(int i=0;i!=inter.size();i++) 
        for(int j=0;j!=inter[i].size();j++)
        {
           if(i == inter[i][j]->partner2) killbuf.push_back(inter[i][j]);
        }
    while(!killbuf.empty()) {delete killbuf.front(); killbuf.pop_front();}
    //
    int lsize=col.size();
    neighbors.resize(lsize);
    inter.resize(lsize);
    dsq.resize(lsize);
    double radiusSquared = r * r;
    // compute mieghbors for the rest of the entities
    int ind1=0,ind2=0;
    for(int i=0;i!=neighbors.size();i++)
    {
    neighbors[i].clear(); dsq[i].clear(); inter[i].clear();
    }
    //  return;
///#pragma omp parallel for
    for (auto i = col.begin(); i!=col.end(); i++)
     {
         col[ind1]->node_id=ind1; // Make Neighbors accesible via properties.
//#pragma omp atomic
         ind2=ind1+1;
//         neighbors[ind2].clear();
         // Vectorize here!
//#pragma omp parallel for
      for (auto j = i + 1; j< col.end(); j++)
      {
            vector<triple*> box1(4);
            (*i)->getbound(&box1);
            vector<triple*> box2(4);
            (*j)->getbound(&box2);
            bool nghbrs = false;
             bool zerodst=false;
            for (int k = 0;k!=box1.size();k++)
            {
                for (int l = 0; l!=box2.size();l++)
                {
                    double dsquared=box1[k]->distanceSquared(*box2[l]);
                   // cout << dsquared << endl;
                   
                    if ( dsquared < radiusSquared and !zerodst)
                    {                                                   
#pragma omp critical
                        {
                     //   cout << dsquared << endl;
                        if(!nghbrs) 
                        {
                            nghbrs = true;

                         neighbors[ind1].push_back(ind2);
                         neighbors[ind2].push_back(ind1);
                         dsq[ind1].push_back(dsquared);
                         dsq[ind2].push_back(dsquared);
                         
                         if(col[ind1]->interacting and col[ind2]->interacting and ifa!=NULL)
                         {
                        //     cout << "INTERACTIONG" << endl;
                             Interaction *m=NULL;
                             m=ifa->Interact(col[ind1],col[ind2]);
                             if(m!=NULL)
                             {
                             m->partner1=ind1;
                             m->partner2=ind2;
                       //     cout <<  m << endl;
                            inter[ind1].push_back(m);
                            inter[ind2].push_back(m);
                          //   cout << "Ready?" << endl;
                             }
                         }
                         
                            
                        }
                        if(nghbrs and dsquared==0 and !zerodst)
                        {
                          dsq[ind1][dsq[ind1].size()-1]=0;
                          dsq[ind2][dsq[ind2].size()-1] =0;
                         //cout << dsq[ind1].size() << endl;
//                         *(prev(dsq[ind2].end()))=0;
                         zerodst=true;
                        if(col[ind1]->interacting and col[ind2]->interacting and ifa!=NULL) // This is probably not computationally effective.
                                            {
                                            Interaction *m=ifa->Interact(col[ind1],col[ind2]);
                                            if(m!=NULL)
                                            {
                                            delete inter[ind1].back();
                                            inter[ind1].pop_back();
                                            inter[ind2].pop_back();
                                            delete m;
                                            }
                                            }
                       //  dsq[ind1].pop_back();
                       //  dsq[ind2].pop_back();
                       //  neighbors[ind1].pop_back();
                       //  neighbors[ind2].pop_back();
                        }
                        if(dsquared==0)
                        {   
                           // cout << "ZERODST" << endl;
                           // nghbrs=true;
                            zerodst=true;
                          //  break;
                        }
                      }
                  }
                  if (zerodst)
                    break;
               }
                  if (zerodst)
                    break;
            }
#pragma omp atomic
           ind2++;
        }
        ind1++;
        /*if (nearestNeighbors[i].empty())
        {
            cout << "No neighbors found for face with index " << i << ".\n";
        }*/
    }
}

class CollisionDetection
{
 public:
    CollisionDetection() {n=NULL;}
    CollisionDetection(Neighborlist *ni) {n=ni;}
    Neighborlist *n;
    bool CheckCollision(int index)
    {
        bool collided=false;
        vector<triple*> f1(4,0);
        vector<triple*> f2(4,0);
        Neighbor *center=n->col[index];
        center->getbound(&f1); 
    //    cout << "INDEX " << index << endl; 
        for(int i=0;i!=n->neighbors[index].size();i++)
        {
   //         cout << "NB" << n->neighbors[index][i] << endl;
            Neighbor *off=n->col[n->neighbors[index][i]];
        off->getbound(&f2); 

//            off->getbound(f2);
            if(n->dsq[index][i]!=0)
            {
            collided=TetraCollision(f1, f2); //TODO ADD More options for collisions
            if(collided) return collided;
            }
        }
        return false;
    }
    
    void triplefloat(float* fp, triple* pt)
    {
        for(int i=0;i<3;i++) fp[i]=(float) pt->p[i];
    }
    
    bool TetraCollision(vector<triple*> &f1, vector<triple*> &f2)
    {
    
    bool res;
    
 //    mid2=f2->eval(0.667, 0.333);

    for (int i = 0; i < 4; i ++)
    {
        for (int j = 0; j < 4; j ++)
        {
            int i1 = (i + 1) % 4;
            int i2 = (i + 2) % 4;
            int i3 = (i + 3) % 4;
            int j1 = (j + 1) % 4;
            int j2 = (j + 2) % 4;
            int j3 = (j + 3) % 4;
            
            float f1f[3][3];
            float f2f[3][3];
            int samecnt=0;
       /*    if(f1[i1]==f2[j1])  return false;;
           if(f1[i1]==f2[j2])  return false;;
           if(f1[i1]==f2[j3])  return false;;
           if(f1[i2]==f2[j1])  return false;;
           if(f1[i2]==f2[j2]) return false;;
           if(f1[i2]==f2[j3])  return false;;
           if(f1[i3]==f2[j1])  return false;;
           if(f1[i3]==f2[j2])  return false;;
           if(f1[i3]==f2[j3])  return false;;*/
          // if(samecnt>0) { return false;}
         /*   triplefloat(f1f[0],f1[i1]);
            triplefloat(f1f[1],f1[i2]);
            triplefloat(f1f[2],f1[i3]);
            triplefloat(f2f[0],f2[j1]);
            triplefloat(f2f[1],f2[j2]);
            triplefloat(f2f[2],f2[j3]);*/

            res = NoDivTriTriIsect (
                            f1[i1]->p, f1[i2]->p, f1[i3]->p,  f2[j1]->p,  f2[j2]->p, f2[j3]->p);
            if (res)
            {
                         return true;
            }
        }
    }

    return false;
   }
    
};

  void InteractionEngine::UpdateInteractions( int index )
    {
      if (n->inter.size()==0) return;
      for (int i=0;i!=n->inter[index].size();i++)
      {
          n->inter[index][i]->update();
      }
    }
    double InteractionEngine::InteractionEnergy( int index)
    {
     if (n->inter.size()==0) return 0.;
      double rv=0;
      for (int i=0;i!=n->inter[index].size();i++)
      {
          rv+=n->inter[index][i]->evaluate();
      }
      return rv;
    }
    double InteractionEngine::GetStored( int index)
    {
     if (n->inter.size()==0) return 0.;
      double rv=0;
      for (int i=0;i!=n->inter[index].size();i++)
      {
          rv+=n->inter[index][i]->get_store();
      }
      return rv;
    }
    void InteractionEngine::SaveInteraction( int index)
       {
      if (n->inter.size()==0) return;
      for (int i=0;i!=n->inter[index].size();i++)
      {
          n->inter[index][i]->store();
      }
    }
    double InteractionEngine::TotalInteractionEnergy(bool recompute)
    {
        double sum=0;
        for(int i=0;i!=n->inter.size();i++)
        {
           for(int k=0;k!=n->inter[i].size();k++) 
               if(i== n->inter[i][k]->partner2)
               {
                 if(!recompute) sum+=n->inter[i][k]->get_store();
                 else sum+=n->inter[i][k]->evaluate(false);
               }
        }
        return sum;
    }
