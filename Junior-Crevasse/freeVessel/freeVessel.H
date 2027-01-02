/*
    freeVessel: a rigid vessel that floats, drifts, turns, runs aground and sinks inside interFoam.

    The hull is a shape moving through a fixed mesh. Cells inside it are driven to the hull's own speed, and the push needed to do
    that is the water's force on the vessel. Newton's law in the horizontal (two directions and heading) then moves it. Up and down it
    sits at a set draft, which can grow with time (flooding her to sink her), until the bed holds her up. She does not roll or trim.

    Used as an fvOption of type freeVessel. Writes vessel/<name>-<start>.dat: time, position, heading, keel, force of the water, of the ground and of
    the tugs, flow through the gap. Writes vessel/maps/<time>.bin: water height and speeds on a grid.
*/
#ifndef freeVessel_H
#define freeVessel_H

#include "cellSetOption.H"
#include "OFstream.H"
#include "Function1.H"
#include "autoPtr.H"

namespace Foam
{
namespace fv
{

class freeVessel : public cellSetOption
{
    // Hull (m): length, beam, depth; lengths of the tapered bow and stern; bilge radius; rake of the ends at the keel
    bool present_;
    scalar L_, B_, D_, bow_, stern_, bilge_, rake_;
    scalar mass_, smear_, free_;

    // State: midships position, heading (0 points along +x, anticlockwise), keel height; rates
    scalar x_, y_, psi_, keel_, u_, v_, r_, ax_, ay_, ar_;
    scalar fx_, fy_, mz_;                       // force of the water
    scalar um_, vm_, rm_;                       // speeds averaged over the last half second

    // Draft wanted, and what tugs or engines do: a point to steer for, with a limit on the push
    autoPtr<Function1<scalar>> draft_, push_, turn_, ahead_;
    autoPtr<Function1<vector>> goal_;           // (x y heading in degrees)
    scalar sinkSpeed_, waterline_;

    // Ground: heights on a regular grid
    scalar gx0_, gy0_, gd_;
    label gnx_, gny_;
    List<scalar> ground_;
    scalar stiff_, bearing_, friction_;

    bool follow_;                               // rides up and down with the water around it

    // Where the flow through the gap is measured
    scalar gapY_, gapLow_, gapHigh_, gapThick_;

    label lastIndex_;
    scalarField c_;                             // driving rate of every cell in the last step
    vectorField w_;                             // and the hull speed there
    autoPtr<OFstream> file_;

    // Maps for the films: water height, speed at the surface and near the bed, on a regular grid
    scalar every_, next_, mapCell_, top_;
    void maps(const scalarField& rho, const vectorField& U);

    // Ground that can wash away: it fills cells of the mesh down to a floor, and the flow over it wears it down
    bool mobile_, mobileOn_;
    List<scalar> floor_;
    scalar rate_, threshold_, steepest_, begin_, rough_, lastWear_, lost_;
    scalarField s_;                             // share of each cell that is soil
    scalarField pull_, samples_;                // stress on the bed, added up since the last change of the ground
    scalarField shown_; scalar shownTime_;      // and averaged for the maps
    void fill();
    void feel(const scalarField& rho, const vectorField& U);
    void wear();

    scalar height(const scalar x, const scalar y) const;
    scalar floorHeight(const scalar x, const scalar y) const;
    //- Half the beam at a place along the hull and a height over the keel
    scalar half(const scalar xl, const scalar zl) const;
    scalar distance(const point& p) const;
    void move(const scalarField& rho, const vectorField& U);

public:

    TypeName("freeVessel");

    freeVessel(const word& name, const word& modelType, const dictionary& dict, const fvMesh& mesh);

    virtual void addSup(const volScalarField& rho, fvMatrix<vector>& eqn, const label fieldi);
    virtual bool read(const dictionary& dict) { return true; }
};

}
}
#endif
