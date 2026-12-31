#pragma once

class NormalProperty;

class NormalProperties: public PropertyList
{
public:
    NormalProperties()
    {   name="Normal";
        szProperty=2;
    }
    vector<duple> reducedNormals;
    virtual bool genpropertiesfromStructure(void *parent);
    duple normang(triple &n)
    {
        duple rd;
        rd.phi=acos(n.z);
        rd.theta=atan2(n.y,n.x);
        //if (n.x<0) rd.theta=2*M_PI-rd.theta;
        return rd;
    }
    triple angnorm(duple *ang)
    {
        triple rn;
        rn.x=cos(ang->theta)*sin(ang->phi);
        rn.y=sin(ang->theta)*sin(ang->phi);
        rn.z=cos(ang->phi);
        return rn;
    }
};

class NormalProperty: public Property
{
public:
    bool update(bool deep=true) {
        if(block!=NULL)  { block->applyBlock(content);
        Vertex *v=(Vertex*) parent;
        v->norm=((NormalProperties *) ptype)->angnorm((duple*) content);}
//        else content=normang(v->norm);
        if(deep)
            for(int i=0; i!=deps.size(); i++) deps[i]->update();
        return true;
    }
    /**
     * @brief Fixes `this->deps` after remeshing. 
     * 
     * @param swapEindex Edge Index that's being remeshed
     * @param allDepEnerP pool of deps to choose from for `this->deps`.
     * @param includeFace include these from `allDepEnerP`.
     * @return `true` as false not implemented
     */
    bool restoreDeps(const int swapEindex,const vector<Property *> allDepEnerP, const Face *includeFace) override {
      FaceVertexMesh *fvm = (FaceVertexMesh *) Property::ptype->parent;
      Edge *swappedEdge = &fvm->edges[swapEindex];

      set<int> depCatgries;                     // fixes `this->deps` category-wise (eg - 
      for (const auto& dep : deps)              //      FaceEnerP separately from EdgeEP)
        depCatgries.emplace(dep->depsCategory);
    
      for (const auto category : depCatgries) {
        // Generate dep list for `category`
        vector<vector<int>> containDeps;
        for (int i = 0; i < deps.size(); i++)
          if (deps[i]->depsCategory == category)
            containDeps.push_back({i, deps[i]->index});
    
        //______________  ADD depCategory rules BELOW _____________________________//

          if (category == FACE_ENER_PROP) {               // FaceEner Category

            // CASE: when `this` is NOT a vertex of the swappedEdge
            if ((swappedEdge->vertA != index) and (swappedEdge->vertB != index)) {
              // Find and remove FaceEP that contain `includeFace`
              int eraseDep = -1;
              for (int i = 0; i < containDeps.size(); i++) {
                if (&fvm->faces[deps[containDeps[i][0]]->index] == includeFace) {
                  eraseDep = containDeps[i][0];
                  deps.erase(deps.begin() + eraseDep);
                  break;    // Only one such face in this case
                }
              }
            } else {
              // CASE: when `this` is a vertex of the swappedEdge
              // Add the FaceEP contained in `includeFace` and NOT already in `deps`
              for (const auto addDep : allDepEnerP)
                if (addDep->depsCategory == FACE_ENER_PROP and (&fvm->faces[addDep->index] == includeFace)) {
                  bool addthis = true;
                  for (const auto inner : containDeps)    // Check if it already exists
                    if (inner[1] == addDep->index)
                      addthis = false;
                  if (addthis) {
                    deps.insert(deps.begin() + containDeps.size(), addDep);
                    break;              // Only one such face in this case
                  }
                }
            }
          } else if (category == EDGE_ENER_PROP_i) {      // Corresponding to `Membrane::setEdgeEnergy()`

            // Generate exclusion data - `excludeEdges`
            vector<int> excludeEdges;
            for (const auto edgeindex: includeFace->edges)
              if (edgeindex != swapEindex)
                excludeEdges.push_back(edgeindex);

            if ((swappedEdge->vertA != index) and (swappedEdge->vertB != index)) {
            // CASE: when `this` is NOT a vertex of the swappedEdge

              // remove excludeEdges from this->deps
              for (const auto excl : excludeEdges) {
                bool rearrange = false;         // all index after erase is reduced by 1.
                for (int i = 0; i < containDeps.size(); i++) {
                  if (rearrange)
                    containDeps[i][0]-=1;
                  if ((double *) &fvm->edges[excl] == deps[containDeps[i][0]]->content) {
                    deps.erase(deps.begin() + containDeps[i][0]);
                    rearrange = true;
                  }
                }
              }

            } else {
            // ADD all deps in allDepEnerP

              // Convert to an unordered set for faster membership checking
              std::unordered_set<Property *> deps_set(deps.begin(), deps.end());
              for (const auto& elem : allDepEnerP) {
                if ((deps_set.find(elem) == deps_set.end()) and 
                    (elem->depsCategory == EDGE_ENER_PROP_i)) {
                  deps.push_back(elem);
                }
              }
            }
          } else if (category == EDGE_ENER_PROP) {        // Corresponding to `Membrane::setBoundaryEnergy()`
            break;        // DO Nothing!
          }
        //______________  ADD depCategory rules ABOVE _____________________________//
    
      }
      return true;
    }
};

bool NormalProperties::genpropertiesfromStructure(void* parent)
{       
    this->parent=parent;
    FaceVertexMesh *fv=(FaceVertexMesh*) parent;
    theProps.resize(fv->vertices.size());
    reducedNormals.resize(fv->vertices.size());
    for(int i=0; i!=fv->vertices.size(); i++)
    {
//            NormalProperty n;
        theProps[i]=new NormalProperty;
        theProps[i]->block=NULL;
        theProps[i]->parent=&fv->vertices[i];
        theProps[i]->deps.clear();
        theProps[i]->state=0;
        theProps[i]->ptype=this;
        theProps[i]->index=i;
        reducedNormals[i]=normang(fv->vertices[i].norm);
        theProps[i]->content=reducedNormals[i].p;
    }
    return true;
}

class VertexProperty : public Property {
  public:
    /**
     * @brief Fixes `this->deps` after remeshing. 
     * 
     * @param swapEindex Edge Index that's being remeshed
     * @param allDepEnerP pool of deps to choose from for `this->deps`.
     * @param includeFace include these from `allDepEnerP`.
     * @return `true` as false not implemented
     */
    bool restoreDeps(const int swapEindex,const vector<Property *> allDepEnerP, const Face *includeFace) override {
      FaceVertexMesh *fvm = (FaceVertexMesh *) ptype->parent;
      Edge *swappedEdge = &fvm->edges[swapEindex];

      set<int> depCatgries;                     // fixes `this->deps` category-wise (eg - 
      for (const auto& dep : deps)              //      FaceEnerP separately from EdgeEP)
        depCatgries.emplace(dep->depsCategory);
    
      for (const auto category : depCatgries) {
        // Generate dep list for `category`
        vector<vector<int>> containDeps;
        for (int i = 0; i < deps.size(); i++)
          if (deps[i]->depsCategory == category)
            containDeps.push_back({i, deps[i]->index});
    

    //______________  ADD depCategory rules BELOW _____________________________//

          if (category == FACE_ENER_PROP) {               // FaceEner Category

            // CASE: when `this` is NOT a vertex of the swappedEdge
            if ((swappedEdge->vertA != index) and (swappedEdge->vertB != index)) {
              // Find and remove FaceEP that contain `includeFace`
              int eraseDep = -1;
              for (int i = 0; i < containDeps.size(); i++) {
                if (&fvm->faces[deps[containDeps[i][0]]->index] == includeFace) {
                  eraseDep = containDeps[i][0];
                  deps.erase(deps.begin() + eraseDep);
                  break;    // Only one such face in this case
                }
              }
            } else {
              // CASE: when `this` is a vertex of the swappedEdge
              // Add the FaceEP contained in `includeFace` and NOT already in `deps`
              for (const auto addDep : allDepEnerP)
                if (addDep->depsCategory == FACE_ENER_PROP and (&fvm->faces[addDep->index] == includeFace)) {
                  bool addthis = true;
                  for (const auto inner : containDeps)    // Check if it already exists
                    if (inner[1] == addDep->index)
                      addthis = false;
                  if (addthis) {
                    deps.insert(deps.begin() + containDeps.size(), addDep);
                    break;              // Only one such face in this case
                  }
                }
            }
          } else if (category == EDGE_ENER_PROP_i) {      // Corresponding to `Membrane::setEdgeEnergy()`

            // Generate exclusion data - `excludeEdges`
            vector<int> excludeEdges;
            for (const auto edgeindex: includeFace->edges)
              if (edgeindex != swapEindex)
                excludeEdges.push_back(edgeindex);

            if ((swappedEdge->vertA != index) and (swappedEdge->vertB != index)) {
            // CASE: when `this` is NOT a vertex of the swappedEdge

              // remove excludeEdges from this->deps
              for (const auto excl : excludeEdges) {
                bool rearrange = false;         // all index after erase is reduced by 1.
                for (int i = 0; i < containDeps.size(); i++) {
                  if (rearrange)
                    containDeps[i][0]-=1;
                  if ((double *) &fvm->edges[excl] == deps[containDeps[i][0]]->content) {
                    deps.erase(deps.begin() + containDeps[i][0]);
                    rearrange = true;
                  }
                }
              }

            } else {
            // ADD all deps in allDepEnerP

              // Convert to an unordered set for faster membership checking
              std::unordered_set<Property *> deps_set(deps.begin(), deps.end());
              for (const auto& elem : allDepEnerP) {
                if ((deps_set.find(elem) == deps_set.end()) and 
                    (elem->depsCategory == EDGE_ENER_PROP_i)) {
                  deps.push_back(elem);
                }
              }
            }
          } else if (category == EDGE_ENER_PROP) {        // Corresponding to `Membrane::setBoundaryEnergy()`
            break;        // DO Nothing!
          }
    
    
    //______________  ADD depCategory rules ABOVE _____________________________//
    
      }
      return true;
    }
};

class VertexProperties: public PropertyList
{
public:
    VertexProperties()
    {   name="Vertex";
        szProperty=3;
    };
    bool genpropertiesfromStructure(void *parent) override
    {
        FaceVertexMesh *fv=(FaceVertexMesh*) parent;
        this->parent=parent;
        theProps.resize(fv->vertices.size());
        for(int i=0; i!=fv->vertices.size(); i++)
        {
            theProps[i]=new VertexProperty;
            theProps[i]->block=NULL;
            theProps[i]->parent=&fv->vertices[i];
            //theProps[i].deps=NULL;
            theProps[i]->index=i;
            theProps[i]->state=0;
            theProps[i]->ptype=this;
            theProps[i]->content=(double*)  fv->vertices[i].pos.p;
        }
        return true;
    }
};    

class EdgeProperty;


class EdgeProperties: public PropertyList
{
public:
    EdgeProperties()
    {   name="Edge";
        szProperty=3;
   //     collidable=false;
   //     energetic=false;
    }
    virtual bool genpropertiesfromStructure(void *parent);

};

class EdgeProperty: public Property
{
public:
    bool update(bool deep=false) { // Dont Dep updating by default.
//        cout << "Called Edge UPDATE" << deep << endl;
        if(deep)
          for(int i=0; i!=deps.size(); i++) { deps[i]->update();}
  //      if(block!=NULL)  { block->applyBlock(content);}
  //      if(deep)
    //        for(int i=0; i!=deps.size(); i++) deps[i]->update();
        return true;
    }
    /**
     * @brief Fixes `this->deps` after remeshing. 
     * 
     * @param swapEindex Edge Index that's being remeshed
     * @param allDepEnerP pool of deps to choose from for `this->deps`.
     * @param excludeFace excludes these from `allDepEnerP`.
     * @return `true` - false not implemented
     */
    bool restoreDeps(const int swapEindex,const vector<Property *> allDepEnerP, const Face *excludeFace) override {
      FaceVertexMesh *fvm = (FaceVertexMesh *) ptype->parent;
      set<int> depCatgries;             // fixes deps category wise (eg - FaceEnerP separately from EdgeEP)
      for (const auto& dep : deps)
        depCatgries.emplace(dep->depsCategory);

      if (index != swapEindex) {                    // do nothing if this->index == swapEindex!
        for (const auto category : depCatgries) {
          // Generate dep list for `category`
          vector<vector<int>> containDeps;
          for (int i = 0; i < deps.size(); i++)
            if (deps[i]->depsCategory == category)
              containDeps.push_back({i, deps[i]->index});

      //______________  ADD depCategory rules BELOW _____________________________//

          if (category == FACE_ENER_PROP) {                   // FaceEner Category
            // Implement FaceEnerSwapping

            // 1.0 Find the index in deps which contain `excludeFace`
            int indexToSwap = -1;
            for (const auto innerVec : containDeps) {
              if (&fvm->faces[deps[innerVec[0]]->index] == excludeFace)
                indexToSwap = innerVec[0];
            }
            
            if (indexToSwap >= 0) {
              // 2.0 Find the one in `allDepEnerP` to swap the above dep index with
              Property *newProp;
              for (const auto props : allDepEnerP)
                if (props->depsCategory == FACE_ENER_PROP) {
                  if (&fvm->faces[props->index] != excludeFace) {
                    newProp = props;
                    break;
                  }
                }

              // 3.0 Swap with the newProp
              deps[indexToSwap] = newProp;
            }


          } else if (category == EDGE_ENER_PROP_i) {            // EdgeEner Category - for `Membrane::setEdgeEnergy()`
            
            // 1.0 Generate exclusion data - `excludeEdges`
            vector<int> excludeEdges;
            for (const auto edgeindex: excludeFace->edges)
              if (edgeindex != swapEindex)
                excludeEdges.push_back(edgeindex);

            // 2.0 remove excludeEdges from this->deps
            for (const auto excl : excludeEdges) {
              bool rearrange = false;         // all index after erase is reduced by 1.
              for (int i = 0; i < containDeps.size(); i++) {
                if (rearrange)
                  containDeps[i][0]-=1;
                if ((double *) &fvm->edges[excl] == deps[containDeps[i][0]]->content) {
                  deps.erase(deps.begin() + containDeps[i][0]);
                  rearrange = true;
                }
              }
              if (rearrange)
                break;            // only one such element exists in `deps` in this case
            }

            // 3.0 add deps contained IN allDepEnerP but NOT in (this->deps or `excludeFace`)
            bool found = false;
            for (const auto addEP : allDepEnerP)
              if ((addEP->depsCategory == EDGE_ENER_PROP_i) and !found) {
                bool addthis = true;
                // 3.1 check `addEP` is already in `this->deps`
                for (const auto innerVec : containDeps)
                  if (innerVec[1] == addEP->index)
                    addthis = false;
                // 3.2 check `addEP` in `excludeFace`
                for (const auto excl : excludeEdges)
                  if ((double *) &fvm->edges[excl] == addEP->content)
                    addthis = false;
                if (addthis) {
                  deps.push_back(addEP);
                  found = true;           // only one such element exists in this case
                  break;
                }
              }
            
          } else if (category == 201){             // EdgeEner Category - for `Membrane::setBoundaryEnergy()`
            break;      // DO nothing!
          }

      //______________  ADD depCategory rules ABOVE _____________________________//
        }
      } else {
        // case when this->index == swapEindex
      }

      return true;
    }  
};


bool EdgeProperties::genpropertiesfromStructure(void* parent)
{
    
        this->parent=parent;
        FaceVertexMesh *fv=(FaceVertexMesh*) parent;
        theProps.resize(fv->edges.size());
        for(int i=0; i!=fv->edges.size(); i++)
        {
            theProps[i]=new EdgeProperty;
            theProps[i]->block=NULL;
            theProps[i]->parent=&fv->edges[i];
            //theProps[i].deps=NULL;
            theProps[i]->index=i;
            theProps[i]->state=0;
            theProps[i]->ptype=this;
            theProps[i]->content=(double* ) &fv->edges[i];
        }
        return true;
    
}


class FaceEnerProperty;

class FaceEnerProperties: public PropertyList
{
public:
    FaceEnerProperties()
    {   name="FaceE";
        collidable=true;
        energetic=true;
        szProperty=sizeof(void*);
    }
    virtual bool genpropertiesfromStructure(void *parent);
};

class FaceEnerProperty: public Property
{
public:
    FaceEnerProperty() {
        depsCategory = FACE_ENER_PROP;
    }
    bool update(bool deep=true) {
    //    if(block!=NULL) block->applyBlock(content); NO BLOCKS
      //  Vertex *v=(Vertex*) parent;
        NTriangle *nag=(NTriangle*) content;
   //     cout << "UPLDATE" << endl;
    //    if(deep) NO DEPS
    //        for(int i=0; i!=deps.size(); i++) deps[i]->update();
        return nag->updatec();
    }
};

 bool FaceEnerProperties::genpropertiesfromStructure(void* parent)
    {
        vector< NTriangle > *tri=(vector < NTriangle > *) parent;
        theProps.resize(tri->size());
        for(int i=0;i!=tri->size();i++)
        {
            theProps[i]=new FaceEnerProperty;
            theProps[i]->block=NULL;
            theProps[i]->parent=NULL;
            theProps[i]->deps.clear();
            theProps[i]->index=i;
            theProps[i]->state=0;
            theProps[i]->ptype=this;
            theProps[i]->content=(double *) &tri->at(i);
        }
        return true;
    }
    
    
    
class EdgeEnerProperty;

class EdgeEnerProperties: public PropertyList
{
public:
    EdgeEnerProperties()
    {   name="EdgeE";
        collidable=false;
        energetic=true;
        szProperty=sizeof(void*);
    }
    virtual bool genpropertiesfromStructure(void *parent);
};

class EdgeEnerProperty: public Property
{
public:
    EdgeEnerProperty(){
        depsCategory = EDGE_ENER_PROP;
    }
    EdgeEnerProperties *ptype;
    bool update(bool deep=true) {
    //    if(block!=NULL) block->applyBlock(content); NO BLOCKS
      //  Vertex *v=(Vertex*) parent;
        return true;
    }
};

 bool EdgeEnerProperties::genpropertiesfromStructure(void* parent)
    {
        // No automatic generation
        return true;
    }

