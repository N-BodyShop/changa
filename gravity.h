#ifndef __GRAVITY_H__
#define __GRAVITY_H__

#include "TreeNode.h"
#include "GenericTreeNode.h"
#include "Space.h"
#include "SimdUtils.h"

extern cosmoType theta;
extern cosmoType thetaMono;
extern double dSoftQuadFrac;
extern int gravActiveBox;

/*
** see (A1) and (A2) of TREESPH: A UNIFICATION OF SPH WITH THE 
** HIERARCHICAL TREE METHOD by Lars Hernquist and Neal Katz.
** APJ Supplemant Series 70:416-446, 1989
** 
** Higher derivative terms c and d for use with quadrupole spline
** softening (Joachim Stadel, Dec. 94).
*/
//
// One version for vectors (T = SimdCosmo) and scalars (T = cosmoType):
// the branches are computed only when a lane needs them and then selected.
//
template <class T>
inline
void SPLINEQ(T invr, T r2, T twoh, T& a, T& b, T& c, T& d)
{
  T dir;
  dir = invr; 
  auto select0 = r2 < twoh * twoh;
  // make common case fast, at the cost of some redundant code
  //   in the infrequent case
  if (none_of(select0)) {
    a = dir;
    b = a*a*a;
    c = COSMO_CONST(3.0)*b*a*a;
    d = COSMO_CONST(5.0)*c*a*a;
  }
  else {
    T u, dih; 
    // a branch that is not computed is not selected below
    T a0 = 0, b0 = 0, c0 = 0, d0 = 0, a1 = 0, b1 = 0, c1 = 0, d1 = 0;
    T a2 = 0, b2 = 0, c2 = 0, d2 = 0;

    dih = COSMO_CONST(2.0)/twoh;
    u = dih/dir;

    if (!all_of(select0)) {
      a0 = dir;
      b0 = a0*a0*a0;
      c0 = COSMO_CONST(3.0)*b0*a0*a0;
      d0 = COSMO_CONST(5.0)*c0*a0*a0;
    }

    auto select1 = u < COSMO_CONST(1.0);
    if (any_of(select1)) {
      a1 = dih*(COSMO_CONST(7.0)/COSMO_CONST(5.0) 
	       - COSMO_CONST(2.0)/COSMO_CONST(3.0)*u*u 
	       + COSMO_CONST(3.0)/COSMO_CONST(10.0)*u*u*u*u
	       - COSMO_CONST(1.0)/COSMO_CONST(10.0)*u*u*u*u*u);
      b1 = dih*dih*dih*(COSMO_CONST(4.0)/COSMO_CONST(3.0) 
		       - COSMO_CONST(6.0)/COSMO_CONST(5.0)*u*u 
		       + COSMO_CONST(1.0)/COSMO_CONST(2.0)*u*u*u);
      c1 = dih*dih*dih*dih*dih*(COSMO_CONST(12.0)/COSMO_CONST(5.0) 
			       - COSMO_CONST(3.0)/COSMO_CONST(2.0)*u);
      d1 = COSMO_CONST(3.0)/COSMO_CONST(2.0)*dih*dih*dih*dih*dih*dih*dir;
    }  
    if (!all_of(select1)) {
      a2 = COSMO_CONST(-1.0)/COSMO_CONST(15.0)*dir 
	+ dih*(COSMO_CONST(8.0)/COSMO_CONST(5.0) 
	       - COSMO_CONST(4.0)/COSMO_CONST(3.0)*u*u + u*u*u
	       - COSMO_CONST(3.0)/COSMO_CONST(10.0)*u*u*u*u 
	       + COSMO_CONST(1.0)/COSMO_CONST(30.0)*u*u*u*u*u);
      b2 = COSMO_CONST(-1.0)/COSMO_CONST(15.0)*dir*dir*dir 
	+ dih*dih*dih*(COSMO_CONST(8.0)/COSMO_CONST(3.0) - COSMO_CONST(3.0)*u 
		       + COSMO_CONST(6.0)/COSMO_CONST(5.0)*u*u 
		       - COSMO_CONST(1.0)/COSMO_CONST(6.0)*u*u*u);
      c2 = COSMO_CONST(-1.0)/COSMO_CONST(5.0)*dir*dir*dir*dir*dir 
	+ COSMO_CONST(3.0)*dih*dih*dih*dih*dir
	+ dih*dih*dih*dih*dih*(COSMO_CONST(-12.0)/COSMO_CONST(5.0) 
			       + COSMO_CONST(1.0)/COSMO_CONST(2.0)*u);
      d2 = -dir*dir*dir*dir*dir*dir*dir
	+ COSMO_CONST(3.0)*dih*dih*dih*dih*dir*dir*dir
	- COSMO_CONST(1.0)/COSMO_CONST(2.0)*dih*dih*dih*dih*dih*dih*dir;
    }

    a = select(select0, select(select1, a1, a2), a0);
    b = select(select0, select(select1, b1, b2), b0);
    c = select(select0, select(select1, c1, c2), c0);
    d = select(select0, select(select1, d1, d2), d0);
  }
}

template <class T>
inline
void SPLINE(T r2, T twoh, T &a, T &b)
{
  T r;
  r = sqrt(r2);
  auto select0 = r < twoh;
  // make common case fast, at the cost of some redundant code
  //   in the infrequent case
  if (none_of(select0)) {
    a = COSMO_CONST(1.0)/r; 
    b = a * a * a; 
  }
  else {
    T u, dih, dir; 
    // a branch that is not computed is not selected below
    T a0 = 0, b0 = 0, a1 = 0, b1 = 0, a2 = 0, b2 = 0;

    dih = COSMO_CONST(2.0)/twoh;
    u = r * dih;
    
    if (!all_of(select0)) {
      a0 = COSMO_CONST(1.0)/r; 
      b0 = a0 * a0 * a0; 
    }

    auto select1 = u < COSMO_CONST(1.0);
    if (any_of(select1)) {
      a1 = dih*(COSMO_CONST(7.0)/COSMO_CONST(5.0) 
		- COSMO_CONST(2.0)/COSMO_CONST(3.0)*u*u 
		+ COSMO_CONST(3.0)/COSMO_CONST(10.0)*u*u*u*u
		- COSMO_CONST(1.0)/COSMO_CONST(10.0)*u*u*u*u*u);
      b1 = dih*dih*dih*(COSMO_CONST(4.0)/COSMO_CONST(3.0) 
			- COSMO_CONST(6.0)/COSMO_CONST(5.0)*u*u 
			+ COSMO_CONST(1.0)/COSMO_CONST(2.0)*u*u*u);     
    }
    if (!all_of(select1)) {
      dir = COSMO_CONST(1.0)/r;
      a2 = COSMO_CONST(-1.0)/COSMO_CONST(15.0)*dir 
	+ dih*(COSMO_CONST(8.0)/COSMO_CONST(5.0) 
	       - COSMO_CONST(4.0)/COSMO_CONST(3.0)*u*u + u*u*u
	       - COSMO_CONST(3.0)/COSMO_CONST(10.0)*u*u*u*u 
	       + COSMO_CONST(1.0)/COSMO_CONST(30.0)*u*u*u*u*u);
      b2 = COSMO_CONST(-1.0)/COSMO_CONST(15.0)*dir*dir*dir 
	+ dih*dih*dih*(COSMO_CONST(8.0)/COSMO_CONST(3.0) - COSMO_CONST(3.0)*u 
		       + COSMO_CONST(6.0)/COSMO_CONST(5.0)*u*u 
		       - COSMO_CONST(1.0)/COSMO_CONST(6.0)*u*u*u);
    }

    a = select(select0, select(select1, a1, a2), a0);
    b = select(select0, select(select1, b1, b2), b0);
  }	
}

//
// Return true if the soften nodes overlap, or if the source node's
// softening overlaps the bounding box; i.e. the forces involve softening
// @param node Node to test
// @param myNode
// @param offset Periodic offset applied to node
//
inline
int openSoftening(Tree::GenericTreeNode *node, Tree::GenericTreeNode *myNode,
		  const OrientedBox<cosmoType> &myBox, Vector3D<cosmoType> offset)
{
  Sphere<cosmoType> s(node->moments.cm + offset, 2.0*node->moments.soft);
  Sphere<cosmoType> myS(myNode->moments.cm, 2.0*myNode->moments.soft);
  if(Space::intersect(myS, s))
      return true;
  return Space::intersect(myBox, s);
}

inline
int openSoftening(Tree::GenericTreeNode *node, Tree::GenericTreeNode *myNode,
		  Vector3D<cosmoType> offset)
{
  return openSoftening(node, myNode, myNode->boundingBox, offset);
}

#ifdef HEXADECAPOLE
//
// A well separated node whose softening overlaps the target is used whole,
// as a softened quadrupole (nodeBucketForceSoftQuad), instead of being
// opened, if its particles share one softening and its radius is at most
// dSoftQuadFrac times the smallest particle softening of node and target.
// Inside the softening the kernel varies on the scale of the softening,
// so a node small against it is expanded accurately to second order.  A
// node mixing softenings (e.g. dark matter and stars) has no one kernel:
// with its mass weighted softening the small-softening particles come out
// oversoftened and the large-softening ones undersoftened.
//
inline bool softQuadAccept(Tree::GenericTreeNode *node,
                           Tree::GenericTreeNode *myNode)
{
  if(dSoftQuadFrac <= 0.0) return false;
  if(node->moments.softMax > COSMO_CONST(1.01)*node->moments.softMin)
      return false;
  cosmoType eps = node->moments.softMin < myNode->moments.softMin
      ? node->moments.softMin : myNode->moments.softMin;
  return node->moments.getRadius() <= dSoftQuadFrac*eps;
}
#endif

#ifdef CMK_VERSION_BLUEGENE
static int forProgress = 0;
#endif

//
// The active particles of a bucket as the force loops use them: arrays of
// their coordinates, loaded once for all the interactions of a list and
// stored back after them. The arrays are padded to a multiple of
// simdCosmoWidth with a dummy particle (the first particle of the array
// with zero softening), whose results are discarded.
//
struct GravTargets {
  enum { nFields = 10, nInline = 64 };
  int n;                          ///< number of active particles
  GravityParticle **p;            ///< the active particles
  cosmoType *x, *y, *z, *soft, *mass, *ax, *ay, *az, *pot, *dt;
  cosmoType buf[nFields*nInline];
  GravityParticle *pbuf[nInline];
  std::vector<cosmoType> bigBuf;
  std::vector<GravityParticle *> bigP;

  /// Load the particles of bucket req on rungs >= activeRung.
  void load(GravityParticle *particles, Tree::GenericTreeNode *req,
            int activeRung) {
    const int nMax = req->lastParticle - req->firstParticle + simdCosmoWidth;
    cosmoType *b = buf;
    p = pbuf;
    if(nMax > nInline) {
      bigBuf.resize(nFields*nMax);
      bigP.resize(nMax);
      b = bigBuf.data();
      p = bigP.data();
    }
    x = b; y = b + nMax; z = b + 2*nMax; soft = b + 3*nMax;
    mass = b + 4*nMax; ax = b + 5*nMax; ay = b + 6*nMax; az = b + 7*nMax;
    pot = b + 8*nMax; dt = b + 9*nMax;
    n = 0;
    for (int j=req->firstParticle; j <= req->lastParticle; ++j) {
      if (particles[j].rung >= activeRung) set(n++, &particles[j], particles[j].soft);
    }
    for (int j = 0; j < simdCosmoWidth - 1; ++j)
      set(n + j, &particles[0], 0.0);
  }
  /// Store the results into the active particles.
  void store() const {
    for (int k = 0; k < n; ++k) {
      p[k]->treeAcceleration = Vector3D<cosmoType>(ax[k], ay[k], az[k]);
      p[k]->potential = pot[k];
      p[k]->dtGrav = dt[k];
    }
  }
private:
  void set(int k, GravityParticle *q, cosmoType s) {
    p[k] = q;
    x[k] = q->position.x; y[k] = q->position.y; z[k] = q->position.z;
    soft[k] = s; mass[k] = q->mass;
    ax[k] = q->treeAcceleration.x; ay[k] = q->treeAcceleration.y;
    az[k] = q->treeAcceleration.z;
    pot[k] = q->potential; dt[k] = q->dtGrav;
  }
};

//
// Forces on the active particles t of a bucket, simdCosmoWidth at a time.
//
inline int partBucketForce(ExternalGravityParticle *part, GravTargets &t,
			   Vector3D<cosmoType> offset) {
  Vector3D<SimdCosmo> r;
  SimdCosmo rsq; 
  SimdCosmo twoh, a, b; 

  for (int i=0; i<t.n; i+=simdCosmoWidth) {
#ifdef CMK_VERSION_BLUEGENE
    if (++forProgress > 200) {
      forProgress = 0;
#ifdef COSMO_EVENTS
      traceUserEvents(networkProgressUE);
#endif
      CmiNetworkProgress();
    }
#endif
    Vector3D<SimdCosmo> packedPos(simdLoadU(t.x + i), simdLoadU(t.y + i),
                                  simdLoadU(t.z + i));
    SimdCosmo packedSoft = simdLoadU(t.soft + i);

    r = -packedPos + offset + part->position; 
    rsq = r.lengthSquared();
    twoh = part->soft + packedSoft; 
    auto nonzero = rsq > COSMO_CONST(0.0); 
    if(any_of(nonzero)) {
      SPLINE(rsq, twoh, a, b);
      if (!all_of(nonzero)) {
	a = select(nonzero, a, SimdCosmo(0));
	b = select(nonzero, b, SimdCosmo(0));
      }
      SimdCosmo packedMass = simdLoadU(t.mass + i);
      SimdCosmo packedDtGrav = simdLoadU(t.dt + i);
      Vector3D<SimdCosmo> packedAcc(simdLoadU(t.ax + i), simdLoadU(t.ay + i),
                                    simdLoadU(t.az + i));
      SimdCosmo packedPotential = simdLoadU(t.pot + i);
      SimdCosmo idt2 = (packedMass + part->mass) * b;       
      idt2 = vmax(idt2, packedDtGrav); 
      packedAcc += r * (b * part->mass);
      packedPotential -= part->mass * a; 
      simdStoreU(packedAcc.x, t.ax + i);
      simdStoreU(packedAcc.y, t.ay + i);
      simdStoreU(packedAcc.z, t.az + i);
      simdStoreU(packedPotential, t.pot + i);
      simdStoreU(idt2, t.dt + i);
    }
  }
  return t.n;
}

//
// Forces of all the particles of an interaction list clist (entries with
// particles, numParticles and offset) on the active particles t of a
// bucket. Each vector of targets stays in registers over the whole list;
// every target sums the particles in the list's order, as calls of
// partBucketForce per particle do.
//
template <class ListVec>
inline void partListForce(ListVec &clist, GravTargets &t) {
  for (int i=0; i<t.n; i+=simdCosmoWidth) {
    Vector3D<SimdCosmo> packedPos(simdLoadU(t.x + i), simdLoadU(t.y + i),
                                  simdLoadU(t.z + i));
    SimdCosmo packedSoft = simdLoadU(t.soft + i);
    SimdCosmo packedMass = simdLoadU(t.mass + i);
    SimdCosmo packedDtGrav = simdLoadU(t.dt + i);
    Vector3D<SimdCosmo> packedAcc(simdLoadU(t.ax + i), simdLoadU(t.ay + i),
                                  simdLoadU(t.az + i));
    SimdCosmo packedPotential = simdLoadU(t.pot + i);
    for (unsigned int k = 0; k < clist.length(); k++) {
      const auto &cli = clist[k];
      for (int j = 0; j < cli.numParticles; j++) {
#ifdef CMK_VERSION_BLUEGENE
        if (++forProgress > 200) {
          forProgress = 0;
#ifdef COSMO_EVENTS
          traceUserEvents(networkProgressUE);
#endif
          CmiNetworkProgress();
        }
#endif
        const auto *part = &cli.particles[j];
        Vector3D<SimdCosmo> r = -packedPos + cli.offset + part->position;
        SimdCosmo rsq = r.lengthSquared();
        SimdCosmo twoh = part->soft + packedSoft;
        auto nonzero = rsq > COSMO_CONST(0.0);
        if(any_of(nonzero)) {
          SimdCosmo a, b;
          SPLINE(rsq, twoh, a, b);
          if (!all_of(nonzero)) {
            a = select(nonzero, a, SimdCosmo(0));
            b = select(nonzero, b, SimdCosmo(0));
          }
          SimdCosmo idt2 = (packedMass + part->mass) * b;
          packedDtGrav = vmax(idt2, packedDtGrav);
          packedAcc += r * (b * part->mass);
          packedPotential -= part->mass * a;
        }
      }
    }
    simdStoreU(packedAcc.x, t.ax + i);
    simdStoreU(packedAcc.y, t.ay + i);
    simdStoreU(packedAcc.z, t.az + i);
    simdStoreU(packedPotential, t.pot + i);
    simdStoreU(packedDtGrav, t.dt + i);
  }
}

inline int partBucketForce(ExternalGravityParticle *part, 
			   Tree::GenericTreeNode *req, 
			   GravityParticle *particles, 
			   Vector3D<cosmoType> offset, int activeRung) {
  GravTargets t;
  t.load(particles, req, activeRung);
  int ret = partBucketForce(part, t, offset);
  t.store();
  return ret; 
}


#ifdef HEXADECAPOLE
//
// Forces of a node whose softening overlaps the bucket: particles
// within the softening (r < twoh from the node's centre of mass) get the
// spline-softened quadrupole, with the raw second moments (traceless mom
// scaled back by radius^2, plus trace/3 on the diagonal) and the softened
// kernel derivatives of SPLINEQ; the others get the hexadecapole.
//
inline int nodeBucketForceSoftQuad(Tree::GenericTreeNode *node,
                                   GravTargets &t,
                                   Vector3D<cosmoType> offset)
{
  MultipoleMoments m = node->moments;
  Vector3D<cosmoType> cm(m.cm + offset);
  const cosmoType u2 = m.getRadius()*m.getRadius();
  const cosmoType t3 = m.trace/COSMO_CONST(3.0);
  const cosmoType qxx = u2*m.mom.xx + t3;
  const cosmoType qyy = u2*m.mom.yy + t3;
  const cosmoType qzz = -u2*(m.mom.xx + m.mom.yy) + t3;
  const cosmoType qxy = u2*m.mom.xy;
  const cosmoType qxz = u2*m.mom.xz;
  const cosmoType qyz = u2*m.mom.yz;
  const cosmoType tr = COSMO_CONST(0.5)*m.trace;

  for (int i=0; i<t.n; i+=simdCosmoWidth) {
    Vector3D<SimdCosmo> packedPos(simdLoadU(t.x + i), simdLoadU(t.y + i),
                                  simdLoadU(t.z + i));
    SimdCosmo packedSoft = simdLoadU(t.soft + i);
    Vector3D<SimdCosmo> r = packedPos - cm;
    SimdCosmo rsq = r.lengthSquared();
    SimdCosmo dir = COSMO_CONST(1.0)/sqrt(rsq);
    SimdCosmo twoh = m.soft + packedSoft;
    Vector3D<SimdCosmo> packedAcc(simdLoadU(t.ax + i), simdLoadU(t.ay + i),
                                  simdLoadU(t.az + i));
    SimdCosmo packedPotential = simdLoadU(t.pot + i);
    SimdCosmo packedMass = simdLoadU(t.mass + i);
    SimdCosmo packedDtGrav = simdLoadU(t.dt + i);
    Vector3D<SimdCosmo> accQ = packedAcc, accH = packedAcc;
    SimdCosmo potQ = packedPotential, potH = packedPotential;
    SimdCosmo idtQ = 0, idtH = 0;
    auto inside = rsq < twoh*twoh;
    if(any_of(inside)) {
      SimdCosmo a, b, c, d;
      SPLINEQ(dir, rsq, twoh, a, b, c, d);
      SimdCosmo qirx = qxx*r.x + qxy*r.y + qxz*r.z;
      SimdCosmo qiry = qxy*r.x + qyy*r.y + qyz*r.z;
      SimdCosmo qirz = qxz*r.x + qyz*r.y + qzz*r.z;
      SimdCosmo qir = COSMO_CONST(0.5)*(qirx*r.x + qiry*r.y + qirz*r.z);
      SimdCosmo qir3 = b*m.totalMass + d*qir - c*tr;
      potQ -= m.totalMass*a + c*qir - b*tr;
      accQ.x -= qir3*r.x - c*qirx;
      accQ.y -= qir3*r.y - c*qiry;
      accQ.z -= qir3*r.z - c*qirz;
      idtQ = (packedMass + m.totalMass)*b;
    }
    if(!all_of(inside)) {
      SimdCosmo magai;
      momEvalFmomrcm<SimdCosmo>(&m.mom, m.getRadius(), dir, r.x, r.y, r.z,
                                &potH, &accH.x, &accH.y, &accH.z, &magai);
      idtH = (packedMass + m.totalMass)*dir*dir*dir;
    }
    packedAcc.x = select(inside, accQ.x, accH.x);
    packedAcc.y = select(inside, accQ.y, accH.y);
    packedAcc.z = select(inside, accQ.z, accH.z);
    packedPotential = select(inside, potQ, potH);
    SimdCosmo idt2 = vmax(select(inside, idtQ, idtH), packedDtGrav);
    simdStoreU(packedAcc.x, t.ax + i);
    simdStoreU(packedAcc.y, t.ay + i);
    simdStoreU(packedAcc.z, t.az + i);
    simdStoreU(packedPotential, t.pot + i);
    simdStoreU(idt2, t.dt + i);
  }
  return t.n;
}
#endif

//
// Calculated forces on the active particles t of bucket req due to the
// multipole of a TreeNode.  Return number of multipoles evaluated.
//
inline
int nodeBucketForce(Tree::GenericTreeNode *node, 
		    Tree::GenericTreeNode *req,  
		    GravTargets &t,
		    Vector3D<cosmoType> offset)
{
  Vector3D<SimdCosmo> r; 
  SimdCosmo rsq;
  SimdCosmo twoh;
  SimdCosmo a,b,c,d;
  MultipoleMoments m = node->moments;
  Vector3D<cosmoType> cm(m.cm + offset);

#ifdef HEXADECAPOLE
  if(openSoftening(node, req, offset)) {
    if(dSoftQuadFrac > 0.0)
      return nodeBucketForceSoftQuad(node, t, offset);
    ExternalGravityParticle tmpPart;
    tmpPart.mass = m.totalMass;
    tmpPart.soft = m.soft;
    tmpPart.position = m.cm;
    int ret = partBucketForce(&tmpPart, t, offset);
    return ret; 
    }
#endif
  for (int i=0; i<t.n; i+=simdCosmoWidth) {
#ifdef CMK_VERSION_BLUEGENE
    if (++forProgress > 200) {
      forProgress = 0;
#ifdef COSMO_EVENTS
      traceUserEvents(networkProgressUE);
#endif
      CmiNetworkProgress();
    }
#endif
    Vector3D<SimdCosmo> packedPos(simdLoadU(t.x + i), simdLoadU(t.y + i),
                                  simdLoadU(t.z + i));
    r = packedPos - cm; 
    rsq = r.lengthSquared();
    SimdCosmo dir = COSMO_CONST(1.0)/sqrt(rsq);
    Vector3D<SimdCosmo> packedAcc(simdLoadU(t.ax + i), simdLoadU(t.ay + i),
                                  simdLoadU(t.az + i));
    SimdCosmo packedPotential = simdLoadU(t.pot + i);
    SimdCosmo packedMass = simdLoadU(t.mass + i);
    SimdCosmo packedDtGrav = simdLoadU(t.dt + i);
#ifdef HEXADECAPOLE
    SimdCosmo magai;
    momEvalFmomrcm<SimdCosmo>(&m.mom, m.getRadius(), dir, r.x, r.y, r.z,
			      &packedPotential,
			      &packedAcc.x,
			      &packedAcc.y,
			      &packedAcc.z, &magai);
    SimdCosmo idt2 = (packedMass + m.totalMass)*dir*dir*dir;
#else
    SimdCosmo packedSoft = simdLoadU(t.soft + i);
    twoh = CONVERT_TO_COSMO_TYPE m.soft + packedSoft;
    SPLINEQ(dir, rsq, twoh, a, b, c, d);
    SimdCosmo qirx = CONVERT_TO_COSMO_TYPE m.xx*r.x 
      + CONVERT_TO_COSMO_TYPE m.xy*r.y + CONVERT_TO_COSMO_TYPE m.xz*r.z;
    SimdCosmo qiry = CONVERT_TO_COSMO_TYPE m.xy*r.x 
      + CONVERT_TO_COSMO_TYPE m.yy*r.y + CONVERT_TO_COSMO_TYPE m.yz*r.z;
    SimdCosmo qirz = CONVERT_TO_COSMO_TYPE m.xz*r.x 
      + CONVERT_TO_COSMO_TYPE m.yz*r.y + CONVERT_TO_COSMO_TYPE m.zz*r.z;
    SimdCosmo qir = COSMO_CONST(0.5)*(qirx*r.x + qiry*r.y + qirz*r.z);
    SimdCosmo tr = COSMO_CONST(0.5)*(CONVERT_TO_COSMO_TYPE m.xx 
				     + CONVERT_TO_COSMO_TYPE m.yy 
				     + CONVERT_TO_COSMO_TYPE m.zz);
    SimdCosmo qir3 = b*CONVERT_TO_COSMO_TYPE m.totalMass + d*qir - c*tr;
    packedPotential -= CONVERT_TO_COSMO_TYPE m.totalMass *a 
      + c * qir - b * tr;      
    packedAcc.x -= qir3*r.x - c*qirx;
    packedAcc.y -= qir3*r.y - c*qiry;
    packedAcc.z -= qir3*r.z - c*qirz;
    SimdCosmo idt2 = (packedMass + CONVERT_TO_COSMO_TYPE m.totalMass)*b;
#endif
    simdStoreU(packedAcc.x, t.ax + i);
    simdStoreU(packedAcc.y, t.ay + i);
    simdStoreU(packedAcc.z, t.az + i);
    simdStoreU(packedPotential, t.pot + i);
    idt2 = vmax(idt2, packedDtGrav);   
    simdStoreU(idt2, t.dt + i); 
  }
  return t.n;
}

inline
int nodeBucketForce(Tree::GenericTreeNode *node, 
		    Tree::GenericTreeNode *req,  
		    GravityParticle *particles, 
		    Vector3D<cosmoType> offset,    
		    int activeRung)
{
  GravTargets t;
  t.load(particles, req, activeRung);
  int ret = nodeBucketForce(node, req, t, offset);
  t.store();
  return ret;
}

/// @brief Gravity opening criterion for a bucket walk.
/// @param node Source node to be tested
/// @param bucketNode Target bucket
/// @param offset Offset of periodic replica
/// @return True if the node's opening radius intersects the
/// boundingBox of the bucket, i.e. the node needs to be opened.

inline bool
openCriterionBucket(Tree::GenericTreeNode *node,
                   Tree::GenericTreeNode *bucketNode,
                   Vector3D<cosmoType> offset // Offset of node
                   ) {

#if COSMO_STATS > 0
  node->used = true;
#endif
  // Always open node if this many particles or fewer.
  const int nMinParticleNode = 6;
  if(node->particleCount <= nMinParticleNode) {
      return true;
      }

  // Note that some of this could be pre-calculated into an "opening radius"
  cosmoType radius = TreeStuff::opening_geometry_factor * node->moments.getRadius() / theta;
  if(radius < node->moments.getRadius())
      radius = node->moments.getRadius();

  Sphere<cosmoType> s(node->moments.cm + offset, radius);
  
#ifdef HEXADECAPOLE
  if(!Space::intersect(bucketNode->boundingBox, s)) {
      // Well separated, now check softening
      if(!openSoftening(node, bucketNode, offset)) {
	  return false; // passed both tests: will be a Hex interaction
      }
      else if(softQuadAccept(node, bucketNode)) {
	  return false; // small against the softening: softened quadrupole
      }
      else {        // Open as monopole?
        radius = TreeStuff::opening_geometry_factor*node->moments.getRadius()/thetaMono;
      Sphere<cosmoType> sM(node->moments.cm + offset, radius);
      return Space::intersect(bucketNode->boundingBox, sM);
      }
      }
  return true;
#else
  return Space::intersect(bucketNode->boundingBox, s);
#endif
}

/// @brief Gravity opening criterion for "double walk".
/// @param node Source node to be tested
/// @param myNode Target node
/// @param offset Offset for periodic replica
/// @param bBucketWise the other walk over these sources (the GPU local walk)
///    decides per bucket, so a decision here must hold for every bucket below
/// @return -1 if there is an intersection
///    0 if no intersection
///    +1 if completely contained
///
/// This is the criterion described in Stadel(2001): if no
/// intersection, then the node is valid for all particles in myNode.
/// If completely contained then it needs to be opened for all
/// particles in myNode.  If a partial intersection, then node needs
/// to be checked by the children of myNode.  If myNode is already a
/// bucket, then only returns 0 or 1 are possible.

inline int openCriterionNode(Tree::GenericTreeNode *node,
                    Tree::GenericTreeNode *myNode,
                    Vector3D<cosmoType> offset,
                    bool bBucketWise = false
                    ) {

#if COSMO_STATS > 0
  node->used = true;
#endif
  // Always open node if this many particles or fewer.
  const int nMinParticleNode = 6;
  if(node->particleCount <= nMinParticleNode) {
      return 1;
      }

  // Note that some of this could be pre-calculated into an "opening radius"
  cosmoType radius = TreeStuff::opening_geometry_factor * node->moments.getRadius() / theta;
  if(radius < node->moments.getRadius())
      radius = node->moments.getRadius();

  Sphere<cosmoType> s(node->moments.cm + offset, radius);
  // Only the active particles of myNode take forces: with -actbox the
  // tests use their box, so each of them still passes the same criterion.
  const OrientedBox<cosmoType> &myBox = gravActiveBox ? myNode->activeBox
                                                      : myNode->boundingBox;

  if(myNode->getType()==Tree::Bucket || myNode->getType()==Tree::CachedBucket || myNode->getType()==Tree::NonLocalBucket){
    if(Space::intersect(myBox, s))
        return 1;
    else
#ifdef HEXADECAPOLE
        {
        // Well separated, now check softening
        if(!openSoftening(node, myNode, myBox, offset)) {
            return 0;   // passed both tests: will be a Hex interaction
            }
        else if(softQuadAccept(node, myNode)) {
            return 0;   // small against the softening: softened quadrupole
            }
        else {      // Open as monopole?
          radius = TreeStuff::opening_geometry_factor*node->moments.getRadius()/thetaMono;
            Sphere<cosmoType> sM(node->moments.cm + offset, radius);
            if(Space::intersect(myBox, sM))
                return 1;
            else
                return 0;
            }
        }
#else
    return 0;
#endif
    }
    else{
        if(Space::intersect(myBox, s)){
            if(Space::contained(myBox,s))
                return 1;
            else
                return -1;
        }
        else
#ifdef HEXADECAPOLE
            {
            if(bBucketWise) {
                // The softening test below uses this node's centre (for a
                // Boundary node, the centre of other pieces' particles too)
                // and opens the source for all buckets, although a bucket
                // may be far from it.  Decide here only when no bucket below
                // can be within softening reach of the source; otherwise
                // the buckets decide.
                cosmoType reach = 2.0*myNode->moments.softMax;
                Vector3D<cosmoType> d(reach, reach, reach);
                OrientedBox<cosmoType> softBox(myNode->boundingBox.lesser_corner - d,
                                               myNode->boundingBox.greater_corner + d);
                Sphere<cosmoType> sS(node->moments.cm + offset,
                                     2.0*node->moments.soft);
                if(!Space::intersect(softBox, sS))
                    return 0;   // a Hex interaction for every bucket
                return -1;
                }
            // Well separated, now check softening
            if(!openSoftening(node, myNode, myBox, offset)) {
                return 0;   // passed both tests: will be a Hex interaction
                }
            else if(softQuadAccept(node, myNode)) {
                return 0;   // small against the softening: softened quadrupole
                }
            else {      // Open as monopole?
                radius = TreeStuff::opening_geometry_factor*node->moments.getRadius()/thetaMono;
                Sphere<cosmoType> sM(node->moments.cm + offset, radius);
                if(Space::intersect(myBox, sM))
                    return 1;
                else
                    return 0;
                }
            }
#else
        return 0;
#endif
    }
}

#endif
