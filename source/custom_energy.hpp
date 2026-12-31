class CustomDepEnergy {
  public:
    virtual double eval(bool tay) = 0;
    virtual bool restore()= 0;          // Restores the dependencies after Remeshing
    virtual void setTriangle() = 0;
    void *linkEnergy = nullptr;                   // Interface for linking Energies
    double tray=0.0, stored=0.0;
    double Correctn=0.0, Try_Correctn=0.0;        // Reserved for correctn term calculations in MC
    Property *ep = nullptr;                         // Parent Energy Properties
    bool store() {
      stored = tray;
      Correctn = Try_Correctn;
      return true;
    }
    /**
     * @brief Used to filter out various CustomDepEnergy.
     * 
     * @param inp 0 / 1 / 2 !RESERVED! for Area / Volume / Curvature from deepProps on MC steps.
     * @param inp otherwise use depsCategory values
     */
    virtual bool hasDeep (int inp){return false;}
};
class CustomDepEnergyFactory {
  public:
    virtual CustomDepEnergy *GetNew(void *parent) = 0;
};

class CustomEdgeEnergy : public CustomDepEnergy {
  public:
    triple *edgeVertA = nullptr, *edgeVertB = nullptr;    // Consider `edgeDir` for boundary direction!
    NTriangle *nt1 = nullptr, *nt2 = nullptr;
    int edgeindex1 = INVALID_INDEX, edgeindex2 = INVALID_INDEX;   // index of boundary `c` of `nt` | 0 reserved for Chainboundary()
    int edgeDir = INVALID_INDEX;                // orientation of edge wrt the boundary; if 1 - requires swapping
    void setParent(EdgeEnerProperty *eep) { ep = eep; }
    void setTriangle() override {
      // Peel Vertex Addresses from mesh.
      FaceVertexMesh *fvm = (FaceVertexMesh *)((Property *)(ep->parent))->ptype->parent;
      Edge *edge = (Edge *)((Property *)(ep->parent))->content;
      edgeVertA = &fvm->vertices[edge->vertA].pos;
      edgeVertB = &fvm->vertices[edge->vertB].pos;

      // ---- Set Triangle inside Boundary ---------- //
      Property *epPrnt = (Property *)ep->parent;
      vector <NTriangle *> ntDeps;
      for (auto dep : epPrnt->deps)
        if (dep->depsCategory == FACE_ENER_PROP) 
          ntDeps.push_back((NTriangle *)dep->content);

      if (ntDeps.size() == 1) 
        nt1 = ntDeps[0];
      else if (ntDeps.size() == 2) {
        // Orientation required to match normals of adjacent
        // faces along line of integration for eg in IntMeanCurvCorrtn
        triple edgeVector, testnt, normal;

        edgeVector = (edgeDir == 0) ? 
            (*edgeVertB - *edgeVertA) : (*edgeVertA - *edgeVertB);
        
        auto posVert = ntDeps[0]->v;
        if (posVert[2] == edgeVertA)
          testnt = (posVert[1] == edgeVertB) ? 
              *posVert[0] - *edgeVertA : *posVert[1] - *edgeVertA;
        else if (posVert[2] == edgeVertB)
          testnt = (posVert[1] == edgeVertA) ?
              *posVert[0] - *edgeVertA : *posVert[1] - *edgeVertA;
        else
          testnt = *posVert[2] - *edgeVertA;

        testnt = testnt % edgeVector;
        
        normal = *ntDeps[0]->n[0];
        if (testnt * normal < 0.0) {
          nt1 = ntDeps[0];
          nt2 = ntDeps[1];
        } else {
          nt1 = ntDeps[1];
          nt2 = ntDeps[0];
        }
        
        // Rebuild Edge index for nt2:
        edgeindex2 = edgeIndexDetect(nt2);

      } else {
        cout << "\n-----------------\n"
             << "Developer Error: FACE_ENER_PROP in `depsCategory` more than 2!\n"
             << "SEGFAULT imminent!"
             << "\n-----------------------------\n";
      }

      // Rebuild Edge index for nt1:
      edgeindex1 = edgeIndexDetect(nt1);

    }

    bool restore() override {
      Property *edgep = (Property *)ep->parent;
      NTriangle *ntnew = NULL;
      // // Find and Set new triangles
      // bool found = false;
      // for (int i = 0; i != edgep->deps.size(); i++) {
      //   if (edgep->deps[i]->ptype->collidable) {
      //     ntnew = (NTriangle *)edgep->deps[i]->content;
      //     if (edgep->deps[i]->content == (void *)nt1) {
      //       found = true;
      //       break;
      //     }
      //   }
      // }
      // // If triangle has changed fix deplist
      // if (found != true) {
      //   ep->deps.clear();
      //   for (int i = 0; i != edgep->deps.size(); i++) {
      //     if (edgep->deps[i]->ptype->collidable)
      //       ep->deps.push_back(edgep->deps[i]);
      //   }
      // }
      // if (ntnew != NULL)
        setTriangle();
      return true;
    }
  private:
    int edgeIndexDetect(NTriangle *nt) {
      // Edge INDEX : Coefficient index     | Implementation
      // 0 -> 1     : 0                     | +-1     // sign depending on direction
      // 1 -> 2     : 1                     | +-2     // do (abs(index) - 1) before use
      // 0 -> 2     : 2                     | +-3

      int redgeindex = -100;

      if (nt->v[0] == edgeVertA)
        redgeindex = nt->v[1] == edgeVertB ? 1 : 3;
      else if (nt->v[1] == edgeVertA)
        redgeindex = nt->v[2] == edgeVertB ? 2 : -1;
      else if (nt->v[2] == edgeVertA)
        redgeindex = nt->v[0] == edgeVertB ? -3 : -2;
      else
        cout << "\n---------------\n"
             << "CRITICAL ERROR:\n `CustomEdgeEnergy:edgeIndexDetect` out of range!"
             << "\n---------------\n";

      if (edgeDir == 1)       // Direction of edgeVertA->edgeVertB wrt the boundary
        redgeindex = redgeindex * -1;

      return redgeindex;
    }
};

class BonnetEdge : public CustomEdgeEnergy {
  public:
    double eval(bool tay) override {
      double kg = nt1->GetProperty("kappag");
      double tau = nt1->GetProperty("tau");
      double l;
      // 1, Line
      double rv = kg * Fourpoint(&l);
      // 2. Corner Turning for Discontinous tangent.
      CustomEdgeEnergy *e = (CustomEdgeEnergy *)linkEnergy;
      rv += crosstan(e) * kg;
      rv += tau * l;

      nt1->SetProperty("JKDebug", rv);
      if (tay)
        tray = rv;
      else
        stored = rv;
      return rv;
    }
    bool hasDeep (int inp) override {
      switch(inp) {
        case (EDGE_ENER_PROP): 
          return true;
        default:
          return false;
      }
    }
  private:
    double crosstan(CustomEdgeEnergy *e) {
      triple dist;
      triple t1, t2;
      triple norm;

      int edgeind1 = abs(edgeindex1) - 1;

      // Eval my own tan at x=1;
      if (edgeindex1 > 0) {
        if (edgeind1 == 2) {
          dist = *nt1->v[2] - *nt1->v[0];
          norm = *nt1->n[0];
        } else {
          dist = *nt1->v[edgeind1 + 1] - *nt1->v[edgeind1];
          norm = *nt1->n[edgeind1 + 1];
        }
      } else {
        if (edgeind1 == 2) {
          dist = *nt1->v[0] - *nt1->v[2];
          norm = *nt1->n[2];
        } else {
          dist = *nt1->v[edgeind1] - *nt1->v[edgeind1 + 1];
          norm = *nt1->n[edgeind1];
        }
      }
      if (nt1->healthyEdge[edgeind1])
        t1 = dist + (nt1->c[edgeind1]);
      else {
        vector <triple> c(10);
        nt1->giveC(0.0, 0.0, &c);
        t1 = dist + c[edgeind1] + (c[edgeind1 + 3]) * 2.0;
      }

      // Eval the other tan at x=0;
      NTriangle *nt_adj = (NTriangle *)e->nt1;
      int ei2 = e->edgeindex1;
      int edgeind2 = abs(ei2) - 1;
      
      if (ei2 > 0) {
        if (edgeind2 == 2)
          dist = *nt_adj->v[2] - *nt_adj->v[0];
        else
          dist = *nt_adj->v[edgeind2 + 1] - *nt_adj->v[edgeind2];
      } else
        if (edgeind2 == 2)
          dist = *nt_adj->v[0] - *nt_adj->v[2];
        else
          dist = *nt_adj->v[edgeind2] - *nt_adj->v[edgeind2 + 1];


      if (nt_adj->healthyEdge[edgeind2]) {
        t2 = dist - (nt_adj->c[edgeind2]);
      } else {
        vector <triple> c(10);
        nt_adj->giveC(0.0, 0.0, &c);
        t2 = dist - c[edgeind2] - (c[edgeind2 + 3]);
      }
      t1 = t1 / t1.abs();
      t2 = t2 / t2.abs();
      // Find orientation.;
      int sgn = 1;
      if (norm * (t1 % t2) < 0)
        sgn = -1;
      return acos(fmin(t1 * t2, 1.0)) * sgn;
    }
    double evol(const double y, double *l) {
      // We'll do this the dumb way:
      // d^T/ds = d T^/dt * dt/ds.
      triple t; // Tangent vector
      triple dt;
      triple norm, dist;
      double t_abs, x;
      int edgeind1 = abs(edgeindex1) - 1;
      if (edgeindex1 < 0)
        x = 1.0 - y;
      else 
        x = y;

      if (edgeDir > 0)
        if (edgeind1 == 2)
          dist = *nt1->v[0] - *nt1->v[2];
        else
          dist = *nt1->v[edgeind1 + 1] - *nt1->v[edgeind1];
      else
          if (edgeind1 == 2)
          dist = *nt1->v[2] - *nt1->v[0];
        else
          dist = *nt1->v[edgeind1] - *nt1->v[edgeind1 + 1];


      if (nt1->healthyEdge[edgeind1]) {
        t = dist + (nt1->c[edgeind1]) * (2 * x - 1);
        dt = nt1->c[edgeind1] * (2.0); // a constant!
      } else {
        vector <triple> c(10);
        nt1->giveC(0.0, 0.0, &c);
        t = dist + nt1->c[edgeind1] * (2 * x - 1) +
            (c[edgeind1 + 3]) * (3 * x * x - 1);
        dt = c[edgeind1] * (2.0) + (c[edgeind1 + 3]) * (6 * x);
      }
      if (edgeind1 == 0)
        norm = nt1->normal(x, 0);
      else if (edgeind1 == 1)
        norm = nt1->normal(1, x);
      else
        norm = nt1->normal(x, x);
      
      t_abs = t.abs();
      *l = t_abs;

      // https://people.math.wisc.edu/~angenent/561/kgsolutions.pdf
      return dt * (norm % t) / (t_abs * t_abs); //*t_abs); // Geodesic c// kg Last one removed due to
                            //line element. --> kg dl
      //  else
    }
    double Fourpoint(double *l) {
      // Four-Point Gauss-Legendre Shifted to [0:1] interval
      double rv = 0;
      double lincr = 0;
      rv += 0.173927422568727 * evol(0.0694318442029737, &lincr);
      (*l) += 0.173927422568727 * lincr;
      rv += 0.173927422568727 * evol(0.930568155797026, &lincr);
      (*l) += 0.173927422568727 * lincr;
      rv += 0.326072577431273 * evol(0.330009478207572, &lincr);
      (*l) += 0.326072577431273 * lincr;
      rv += 0.326072577431273 * evol(0.6699905217924281, &lincr);
      (*l) += 0.326072577431273 * lincr;
      return rv;
    }
};

class BonnetEdgeFactory : public CustomDepEnergyFactory {
  public:
    CustomDepEnergy *GetNew(void *parent) override {
    EdgeEnerProperty *ep = (EdgeEnerProperty *)parent;
    BonnetEdge *bne = new BonnetEdge;
    bne->setParent(ep);
    bne->linkEnergy = NULL;
    return bne;
  }
};

class TauEdge : public CustomEdgeEnergy {
  public:
    double eval(bool tay) override {
      double tau = nt1->GetProperty("tau");
      // 1, Line
      double rv = tau * Fourpoint();
      if (tay)
        tray = rv;
      else
        stored = rv;
      return rv;
    }
    bool hasDeep (int inp) override {
      switch(inp) {
        case (EDGE_ENER_PROP): 
          return true;
        default:
          return false;
      }
    }
  private:
    double evol(const double x) {
      triple t; // Tangent vector
      triple dist;
      int edgeind1 = abs(edgeindex1) - 1;

      if (edgeind1 == 2)
        dist = *nt1->v[0] - *nt1->v[2];
      else
        dist = *nt1->v[edgeind1 + 1] - *nt1->v[edgeind1];

      if (nt1->healthyEdge[edgeind1]) {
        t = dist + (nt1->c[edgeind1]) * (2 * x - 1);
      } else { // Eq (7) of manuscript
        vector <triple> c(10);
        nt1->giveC(0.0, 0.0, &c);
        t = dist + c[edgeind1] * (2 * x - 1) + (c[edgeind1 + 3]) * (3 * x * x - 1);
      }
      return t.abs();
    }
    double Fourpoint() {
      // Four-Point Gauss-Legendre Shifted to [0:1] interval
      double rv = 0;

      rv += 0.173927422568727 * evol(0.0694318442029737);
      rv += 0.173927422568727 * evol(0.930568155797026);
      rv += 0.326072577431273 * evol(0.330009478207572);
      rv += 0.326072577431273 * evol(0.6699905217924281);
      return rv;
    }
};

class TauEdgeFactory : public CustomDepEnergyFactory {
  public:
    CustomDepEnergy *GetNew(void *parent) {
    EdgeEnerProperty *ep = (EdgeEnerProperty *)parent;
    TauEdge *tau = new TauEdge;
    tau->setParent(ep);
    tau->linkEnergy = NULL;
    return tau;
  }
};


class CustomEdgeTemplate : public CustomEdgeEnergy {
  public:
    double eval(bool tay) override {
      Property *edgep = (Property *)ep->parent;

      if (nt2 == nullptr) {
        // Avoid Mesh boundary
        return 0.0;
      }

      double kappa = 0.5 * (nt1->GetProperty("kappa") + nt2->GetProperty("kappa"));
      double rv = Fourpoint();
      rv = 1.0;

      nt1->SetProperty("Tri1", rv);
      nt2->SetProperty("Tri2", rv);

      if (tay)
        tray = rv;
      else {
        tray = rv;
        stored = rv;
      }
      return rv;
    }
    /**
     * @brief Used to filter out various CustomDepEnergy.
     * 
     * @param inp 0 / 1 / 2 !RESERVED! for Area / Volume / Curvature from 
     * deepProps on MC steps (Used in curvature correction). Otherwise use 
     * `depsCategory` values.
     * 
     */
    bool hasDeep (int inp) override {
      switch(inp) {
        case (EDGE_ENER_PROP):
          return true;
        default:
          return false;
      }
    }
  private:
    double tangent(const double y) {
      // Edge INDEX : Coefficient index     | Implementation
      // 0 -> 1     : 0                     | +-1     // sign depending on direction
      // 1 -> 2     : 1                     | +-2     // do (abs(index) - 1) before use
      // 0 -> 2     : 2                     | +-3

      triple t, dist; // Tangent vector
      double x;

      // Do similar with edgeindex2, nt2 //
      if (edgeindex1 < 0)
        x = 1.0 - y;
      else 
        x = y;

      int temp = abs(edgeindex1) - 1;
      if (edgeindex1 > 0)
        if (temp == 2)
          dist = *nt1->v[2] - *nt1->v[0];
        else
          dist = *nt1->v[temp + 1] - *nt1->v[temp];
      else
        if (temp == 2)
          dist = *nt1->v[0] - *nt1->v[2];
        else
          dist = *nt1->v[temp] - *nt1->v[temp + 1];        


      if (nt1->healthyEdge[temp])
        t = dist + (nt1->c[temp]) * (2 * x - 1);
      else {
        vector <triple> c(3);
        nt1->giveC(0.0, 0.0, &c);
        t = dist + c[temp] * (2 * x - 1) + (c[temp + 3]) * (3 * x * x - 1);
      }
      return t.abs();
    }
    
    double Fourpoint() {
      /// Fourpoint
      double rv = 0.0;
      rv += 0.173927422568727 * tangent(0.0694318442029737);
      rv += 0.173927422568727 * tangent(0.930568155797026);
      rv += 0.326072577431273 * tangent(0.33000947820757187);
      rv += 0.326072577431273 * tangent(0.6699905217924281);
      return rv;
    }
};
class CDEFactoryTemplate : public CustomDepEnergyFactory {
public:
  CustomDepEnergy *GetNew(void *parent) {
    EdgeEnerProperty *ep = (EdgeEnerProperty *)parent;
    CustomEdgeTemplate *cet = new CustomEdgeTemplate;
    cet->setParent(ep);
    cet->setTriangle();
    cet->linkEnergy = NULL;
    return cet;
  }
};

