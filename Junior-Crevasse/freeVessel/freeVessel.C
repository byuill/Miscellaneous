#include "freeVessel.H"
#include "addToRunTimeSelectionTable.H"
#include "fvMatrices.H"
#include "IFstream.H"
#include "IOdictionary.H"
#include "mathematicalConstants.H"
#include <fstream>
#include <vector>

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(freeVessel, 0);
    addToRunTimeSelectionTable(option, freeVessel, dictionary);
}
}

static const Foam::scalar deg = Foam::constant::mathematical::pi/180;
static const Foam::scalar rhoW = 1000, g = 9.81;

Foam::scalar Foam::fv::freeVessel::height(const scalar x, const scalar y) const
{
    const scalar a = min(max((x - gx0_)/gd_, scalar(0)), scalar(gnx_ - 1.001)), b = min(max((y - gy0_)/gd_, scalar(0)), scalar(gny_ - 1.001));
    const label i = label(a), j = label(b);
    const scalar s = a - i, t = b - j;
    #define H(I, J) ground_[(J)*gnx_ + (I)]
    return (1 - t)*((1 - s)*H(i, j) + s*H(i + 1, j)) + t*((1 - s)*H(i, j + 1) + s*H(i + 1, j + 1));
    #undef H
}

Foam::scalar Foam::fv::freeVessel::floorHeight(const scalar x, const scalar y) const
{
    const label i = min(max(label((x - gx0_)/gd_ + 0.5), label(0)), gnx_ - 1), j = min(max(label((y - gy0_)/gd_ + 0.5), label(0)), gny_ - 1);
    return floor_[j*gnx_ + i];
}

Foam::scalar Foam::fv::freeVessel::half(const scalar xl, const scalar zl) const
{
    const scalar up = min(max(zl/D_, scalar(0)), scalar(1)), cut = rake_*(1 - up);
    const scalar front = 0.5*L_ - cut, back = 0.5*L_ - 1.5*cut;
    scalar b = 0.5*B_;
    if (xl > front - bow_)
    {
        const scalar s = (xl - (front - bow_))/bow_;
        b *= s >= 1 ? 0 : 1 - Foam::pow(s, 1.9);
    }
    else if (-xl > back - stern_)
    {
        const scalar s = (-xl - (back - stern_))/stern_;
        b *= s >= 1 ? 0 : 1 - Foam::pow(s, 2.4);
    }
    if (zl < bilge_)
    {
        const scalar e = bilge_ - max(zl, scalar(0));
        b -= bilge_ - Foam::sqrt(max(bilge_*bilge_ - e*e, scalar(0)));
    }
    return max(b, scalar(0));
}

Foam::scalar Foam::fv::freeVessel::distance(const point& p) const
{
    const scalar dx = p.x() - x_, dy = p.y() - y_, c = Foam::cos(psi_), s = Foam::sin(psi_);
    const scalar xl = c*dx + s*dy, yl = -s*dx + c*dy, zl = p.z() - keel_;
    if (mag(xl) > 0.5*L_ + 5 || mag(yl) > 0.5*B_ + 5 || zl < -3*smear_ || zl > D_ + 3*smear_) return GREAT;
    // The waterline runs at a slant at the ends, so the gap across is more than the distance to the skin
    const scalar b = half(xl, max(zl, scalar(0)));
    const scalar e = 0.5, slope = (half(xl + e, max(zl, scalar(0))) - half(xl - e, max(zl, scalar(0))))/(2*e);
    const scalar side = b > 0 ? (mag(yl) - b)/Foam::sqrt(1 + slope*slope) : max(mag(yl), 0.5*smear_) + smear_;
    return max(side, max(-zl, zl - D_));
}

Foam::fv::freeVessel::freeVessel(const word& name, const word& modelType, const dictionary& dict, const fvMesh& mesh)
:
    cellSetOption(name, modelType, dict, mesh),
    present_(coeffs_.lookupOrDefault("present", true)),
    L_(coeffs_.get<scalar>("length")), B_(coeffs_.get<scalar>("beam")), D_(coeffs_.get<scalar>("depth")),
    bow_(coeffs_.get<scalar>("bow")), stern_(coeffs_.get<scalar>("stern")), bilge_(coeffs_.get<scalar>("bilge")), rake_(coeffs_.lookupOrDefault("rake", 0.0)),
    mass_(coeffs_.get<scalar>("mass")), smear_(coeffs_.get<scalar>("smear")), free_(coeffs_.lookupOrDefault("release", 0.0)),
    x_(0), y_(0), psi_(0), keel_(0), u_(0), v_(0), r_(0), ax_(0), ay_(0), ar_(0), fx_(0), fy_(0), mz_(0), um_(0), vm_(0), rm_(0),
    draft_(Function1<scalar>::New("draft", coeffs_)), push_(Function1<scalar>::New("push", coeffs_)), turn_(Function1<scalar>::New("turn", coeffs_)),
    ahead_(Function1<scalar>::New("ahead", coeffs_)), goal_(Function1<vector>::New("goal", coeffs_)),
    sinkSpeed_(coeffs_.lookupOrDefault("sinkSpeed", 0.1)), waterline_(coeffs_.lookupOrDefault("waterline", 0.0)),
    stiff_(coeffs_.lookupOrDefault("stiffness", 1.5e5)), bearing_(coeffs_.lookupOrDefault("bearing", 8e4)), friction_(coeffs_.lookupOrDefault("friction", 0.35)),
    follow_(coeffs_.lookupOrDefault("followWater", false)),
    gapY_(coeffs_.get<scalar>("gapY")), gapLow_(coeffs_.get<scalar>("gapLow")), gapHigh_(coeffs_.get<scalar>("gapHigh")), gapThick_(coeffs_.lookupOrDefault("gapThick", 2.5)),
    lastIndex_(-1), every_(coeffs_.lookupOrDefault("mapEvery", 1.0)), next_(0), mapCell_(coeffs_.lookupOrDefault("mapCell", 1.25)), top_(0), c_(mesh.nCells(), Zero), w_(mesh.nCells(), Zero),
    mobile_(coeffs_.found("floor")), mobileOn_(false), rate_(0), threshold_(0), steepest_(1), begin_(GREAT), rough_(coeffs_.lookupOrDefault("roughness", 0.01)), lastWear_(mesh.time().value()), lost_(0), s_(mesh.nCells(), Zero), shownTime_(0)
{
    top_ = mesh.bounds().max().z(); next_ = mesh.time().value();
    fieldNames_.setSize(1, "U");
    applied_.setSize(1, false);

    const vector start(coeffs_.get<vector>("start"));
    x_ = start.x(); y_ = start.y(); psi_ = start.z()*deg; keel_ = waterline_ - draft_->value(mesh.time().value());

    {
        fileName f(coeffs_.get<fileName>("ground")); f.expand();
        IFstream in(f);
        if (!in.good()) FatalErrorInFunction << "Cannot read " << f << exit(FatalError);
        in >> gnx_ >> gny_ >> gx0_ >> gy0_ >> gd_;
        ground_.setSize(gnx_*gny_);
        forAll(ground_, i) in >> ground_[i];
    }

    pull_.setSize(ground_.size(), Zero); samples_.setSize(ground_.size(), Zero); shown_.setSize(ground_.size(), Zero);
    if (mobile_)
    {
        fileName f(coeffs_.get<fileName>("floor")); f.expand();
        IFstream in(f); label a, b; scalar x, y, d; in >> a >> b >> x >> y >> d;
        floor_.setSize(ground_.size()); forAll(floor_, i) in >> floor_[i];
        // mm an hour per pascal, times the speed-up, as metres a second per pascal
        rate_ = coeffs_.get<scalar>("erodibility")*1e-3/3600*coeffs_.get<scalar>("speedUp");
        threshold_ = coeffs_.get<scalar>("threshold"); steepest_ = coeffs_.get<scalar>("steepest"); begin_ = coeffs_.get<scalar>("erodeFrom");
        // The ground as it was when a run was stopped
        const fileName kept(mesh.time().globalPath()/"vessel"/("ground-" + mesh.time().timeName() + ".bin"));
        std::ifstream old(kept.c_str(), std::ios::binary);
        if (old) { old.read(reinterpret_cast<char*>(ground_.data()), sizeof(scalar)*ground_.size()); old.read(reinterpret_cast<char*>(&lost_), sizeof(scalar)); Info<< "Ground carried on from " << kept << endl; }
        fill();
    }

    // Carry on from a stopped run
    IOobject saved(name + "State", mesh.time().timeName(), "uniform", mesh.time(), IOobject::READ_IF_PRESENT, IOobject::NO_WRITE, false);
    if (saved.typeHeaderOk<IOdictionary>(true))
    {
        const IOdictionary d(saved); label k = 0;
        for (scalar* a : {&x_, &y_, &psi_, &keel_, &u_, &v_, &r_, &ax_, &ay_, &ar_, &fx_, &fy_, &mz_, &um_, &vm_, &rm_}) *a = d.lookupOrDefault<scalar>("s" + Foam::name(k++), 0);
    }
    if (Pstream::master())
    {
        const fileName d(mesh.time().globalPath()/"vessel"); mkDir(d);
        file_.reset(new OFstream(d/(name + "-" + mesh.time().timeName() + ".dat")));
        file_() << "# time x y heading_deg keel | water Fx Fy Mz | ground Fx Fy Mz | tugs Fx Fy Mz | gap_flow_m3s | vx vy turn | soil_lost_m3" << endl;
    }
}

void Foam::fv::freeVessel::move(const scalarField& rho, const vectorField& U)
{
    const scalar t = mesh_.time().value(), dt = mesh_.time().deltaTValue();
    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.C();

    // Push of the water on the hull: what it took to hold the cells at the hull's speed
    vector F(Zero); scalar M = 0, Q = 0, rim = 0, rimZ = 0;
    forAll(c_, i)
    {
        if (c_[i] > 0)
        {
            const vector f(c_[i]*(U[i] - w_[i]));
            F += f; M += (C[i].x() - x_)*f.y() - (C[i].y() - y_)*f.x();
        }
        // The water surface just outside the hull, for a vessel that rides up and down with it
        if (follow_ && rho[i] > 0.1*rhoW && rho[i] < 0.9*rhoW && mag(C[i].x() - x_) < 0.5*L_ + 4 && mag(C[i].y() - y_) < 0.5*L_ + 4)
        {
            const scalar d = distance(point(C[i].x(), C[i].y(), keel_ + 0.5*D_)); if (d > smear_ && d < 4) { rim += V[i]; rimZ += V[i]*C[i].z(); }
        }
        if (mag(C[i].y() - gapY_) < 0.5*gapThick_ && C[i].x() > gapLow_ && C[i].x() < gapHigh_)
        {
            Q -= U[i].y()*V[i]*min(rho[i]/rhoW, scalar(1))/gapThick_;
        }
    }
    reduce(F, sumOp<vector>()); reduce(M, sumOp<scalar>()); reduce(Q, sumOp<scalar>());
    reduce(rim, sumOp<scalar>()); reduce(rimZ, sumOp<scalar>());
    if (rim > 0) waterline_ += min(dt/1.5, scalar(1))*(rimZ/rim - waterline_);

    vector ground(Zero), tug(Zero);
    if (present_)
    {
        fx_ = F.x(); fy_ = F.y(); mz_ = M;

        const scalar co = Foam::cos(psi_), si = Foam::sin(psi_);

        // Up and down: settle to the wanted draft unless the bed holds her
        const scalar want = draft_->value(t), now = waterline_ - keel_;
        scalar hold = 0, area = 0;
        const label nl = max(label(L_/2.5), 8), nb = max(label(B_/2.5), 3);
        for (label i = 0; i < nl; ++i) for (label j = 0; j < nb; ++j)
        {
            const scalar xl = L_*((i + 0.5)/nl - 0.5), yl = B_*((j + 0.5)/nb - 0.5);
            if (mag(yl) > half(xl, 0.6*bilge_ + 0.1)) continue;
            const scalar a = L_*B_/(nl*nb), d = height(x_ + co*xl - si*yl, y_ + si*xl + co*yl) - keel_;
            area += a; if (d > 0) hold += bearing_*d*a;
        }
        const scalar heavy = rhoW*g*area*(want - now);                // weight not carried by the water
        const scalar rate = min(max((heavy - hold)/(rhoW*g*area)*0.5, -sinkSpeed_), sinkSpeed_);
        keel_ -= rate*dt;
        const scalar press = max(hold, scalar(0));                     // on the bed

        // Sideways: points round the keel against the ground
        const label n = max(label(2*(L_ + B_)/2.0), 24);
        for (label i = 0; i < n; ++i)
        {
            const scalar s = scalar(i)/n*2*L_;
            const scalar xl = s < L_ ? 0.5*L_ - s : s - 1.5*L_, side = s < L_ ? 1 : -1;
            const scalar yl = side*half(xl, bilge_ + 0.3), rx = co*xl - si*yl, ry = si*xl + co*yl;
            const scalar px = x_ + rx, py = y_ + ry, d = height(px, py) - (keel_ + 0.3);
            if (d <= 0) continue;
            const scalar e = 0.75, hx = (height(px + e, py) - height(px - e, py))/(2*e), hy = (height(px, py + e) - height(px, py - e))/(2*e), m = Foam::sqrt(hx*hx + hy*hy) + 1e-6;
            const scalar steep = min(m/0.3, scalar(1)), ux = u_ - r_*ry, uy = v_ + r_*rx, sp = Foam::sqrt(ux*ux + uy*uy) + 0.05;
            const scalar N = stiff_*min(d, scalar(4))*(2*(L_ + B_)/n)/2.0*steep;
            const scalar out = -(ux*hx + uy*hy)/m;                     // moving out of the bank
            const scalar Nd = N*(out > 0 ? 0.35 : 1);                  // earth gives way and hardly springs back
            const vector f(-Nd*hx/m - friction_*N*ux/sp, -Nd*hy/m - friction_*N*uy/sp, 0);
            ground.x() += f.x(); ground.y() += f.y(); ground.z() += rx*f.y() - ry*f.x();
        }
        {
            const scalar sp = Foam::sqrt(u_*u_ + v_*v_) + 0.02, lim = friction_*press;
            ground.x() -= lim*u_/sp; ground.y() -= lim*v_/sp; ground.z() -= lim*0.25*L_*r_/(mag(r_) + 0.0005);
        }

        // Tugs steer for the goal with a limited push; engines ahead along the hull
        const vector goal(goal_->value(t)); const scalar most = push_->value(t), twist = turn_->value(t), e = ahead_->value(t);
        vector p(0.02*mass_*(goal.x() - x_) - 0.25*mass_*u_, 0.02*mass_*(goal.y() - y_) - 0.25*mass_*v_, 0);
        if (mag(p) > most) p *= most/mag(p);
        scalar off = goal.z()*deg - psi_; while (off > constant::mathematical::pi) off -= 2*constant::mathematical::pi; while (off < -constant::mathematical::pi) off += 2*constant::mathematical::pi;
        const scalar I = mass_*sqr(0.26*L_);
        scalar q = 0.02*I*off - 0.25*I*r_; q = min(max(q, -twist), twist);
        tug = vector(p.x() + e*co, p.y() + e*si, q);

        if (t > free_)
        {
            // The water already inside the hull shape moves with it. Water pushed aside answers one step late, so an extra mass and an extra
            // drag act on quick changes only: both compare with the recent average and vanish for steady or slowly changing motion.
            const scalar mv = 6*mass_, Iv = 8*I, dv = 4*mass_, Id = 6*I, fa = min(dt/0.4, scalar(1)), fu = min(dt/0.5, scalar(1));
            scalar a = (fx_ + ground.x() + tug.x() + mv*ax_ - dv*(u_ - um_))/(mv + dv*dt), b = (fy_ + ground.y() + tug.y() + mv*ay_ - dv*(v_ - vm_))/(mv + dv*dt), c = (mz_ + ground.z() + tug.z() + Iv*ar_ - Id*(r_ - rm_))/(Iv + Id*dt);
            // Limits well above what a hull this heavy can do
            const scalar top = 0.8, spin = 1.2/L_;
            a = min(max(a, -top), top); b = min(max(b, -top), top); c = min(max(c, -spin), spin);
            ax_ += fa*(a - ax_); ay_ += fa*(b - ay_); ar_ += fa*(c - ar_);
            u_ = min(max(u_ + a*dt, scalar(-6)), scalar(6)); v_ = min(max(v_ + b*dt, scalar(-6)), scalar(6)); r_ = min(max(r_ + c*dt, -10/L_), 10/L_);
            um_ += fu*(u_ - um_); vm_ += fu*(v_ - vm_); rm_ += fu*(r_ - rm_);
            x_ += u_*dt; y_ += v_*dt; psi_ += r_*dt;
        }
    }

    if (Pstream::master())
    {
        file_() << t << ' ' << x_ << ' ' << y_ << ' ' << psi_/deg << ' ' << keel_ << ' ' << fx_ << ' ' << fy_ << ' ' << mz_ << ' ' << ground.x() << ' ' << ground.y() << ' ' << ground.z()
            << ' ' << tug.x() << ' ' << tug.y() << ' ' << tug.z() << ' ' << Q << ' ' << u_ << ' ' << v_ << ' ' << r_ << ' ' << lost_ << endl;
    }
    // Saved beside each stored time, so a stopped run can go on
    if (mesh_.time().writeTime())
    {
        if (mobile_ && Pstream::master())
        {
            std::ofstream out((mesh_.time().globalPath()/"vessel"/("ground-" + mesh_.time().timeName() + ".bin")).c_str(), std::ios::binary);
            out.write(reinterpret_cast<const char*>(ground_.cdata()), sizeof(scalar)*ground_.size()); out.write(reinterpret_cast<const char*>(&lost_), sizeof(scalar));
        }
        IOdictionary d(IOobject(name_ + "State", mesh_.time().timeName(), "uniform", mesh_.time(), IOobject::NO_READ, IOobject::NO_WRITE, false));
        label k = 0;
        for (const scalar a : {x_, y_, psi_, keel_, u_, v_, r_, ax_, ay_, ar_, fx_, fy_, mz_, um_, vm_, rm_}) d.add(word("s" + Foam::name(k++)), a);
        d.regIOobject::write();
    }
}

void Foam::fv::freeVessel::fill()
{
    const vectorField& C = mesh_.C(); const scalarField& V = mesh_.V();
    forAll(s_, i)
    {
        const scalar tall = 0.4*Foam::cbrt(V[i]/0.4);      // cells are 0.4 as tall as wide
        s_[i] = min(max((height(C[i].x(), C[i].y()) - C[i].z())/tall + 0.5, scalar(0)), scalar(1));
    }
}

void Foam::fv::freeVessel::feel(const scalarField& rho, const vectorField& U)
{
    // Stress from the speed a little way off the bed and the law of the wall, booked on the patch of ground straight below along the slope
    const vectorField& C = mesh_.C();
    forAll(C, i)
    {
        if (rho[i] < 0.5*rhoW || s_[i] >= 0.5 || c_[i] > 0) continue;
        const scalar x = C[i].x(), y = C[i].y(), up = C[i].z() - height(x, y);
        if (up < 0 || up > 4.5) continue;
        const scalar e = 1, hx = (height(x + e, y) - height(x - e, y))/(2*e), hy = (height(x, y + e) - height(x, y - e))/(2*e), k = Foam::sqrt(1 + hx*hx + hy*hy), d = up/k;
        if (d < 0.35 || d > 1.5) continue;
        const label a = label((x + hx*d/k - gx0_)/gd_ + 0.5), b = label((y + hy*d/k - gy0_)/gd_ + 0.5);
        const scalar q = 0.4/Foam::log(d/rough_), stress = rhoW*q*q*magSqr(U[i]);
        for (label m = -1; m <= 1; ++m) for (label n = -1; n <= 1; ++n)
        {
            const label p = a + m, r = b + n; if (p < 0 || r < 0 || p >= gnx_ || r >= gny_) continue;
            const scalar w = (m ? 0.5 : 1)*(n ? 0.5 : 1); pull_[r*gnx_ + p] += w*stress; samples_[r*gnx_ + p] += w;
        }
    }
}

void Foam::fv::freeVessel::wear()
{
    const scalar t = mesh_.time().value(), step = t - lastWear_; lastWear_ = t;
    reduce(pull_, sumOp<scalarField>()); reduce(samples_, sumOp<scalarField>());
    forAll(pull_, i) { pull_[i] = samples_[i] > 0 ? pull_[i]/samples_[i] : 0; shown_[i] += pull_[i]*step; }
    shownTime_ += step;
    if (mobile_ && t > begin_)
    {
        const scalar cell = gd_*gd_; scalarField h(ground_.size()); forAll(h, i) h[i] = ground_[i];
        for (label j = 1; j < gny_ - 1; ++j) for (label i = 1; i < gnx_ - 1; ++i)
        {
            const label e = j*gnx_ + i; if (ground_[e] <= floor_[e] + 1e-4) continue;
            const scalar sx = (ground_[e + 1] - ground_[e - 1])/(2*gd_), sy = (ground_[e + gnx_] - ground_[e - gnx_])/(2*gd_);
            // Worn off square to the surface, so a steep bank moves sideways
            const scalar off = rate_*max(pull_[e] - threshold_, scalar(0))*step*min(Foam::sqrt(1 + sx*sx + sy*sy), scalar(2));
            h[e] = max(ground_[e] - off, floor_[e]); lost_ += (ground_[e] - h[e])*cell;
        }
        // Banks steeper than they can stand slide down; the soil stays and the water then takes it from the foot
        for (label pass = 0; pass < 12; ++pass)
        {
            bool moved = false;
            for (label j = 1; j < gny_ - 1; ++j) for (label i = 1; i < gnx_ - 1; ++i)
            {
                const label e = j*gnx_ + i;
                for (const label o : {e + 1, e + gnx_})
                {
                    const scalar over = mag(h[e] - h[o]) - steepest_*gd_; if (over <= 1e-3) continue;
                    const label hi = h[e] > h[o] ? e : o, lo = h[e] > h[o] ? o : e; const scalar m = min(0.25*over, h[hi] - floor_[hi]); if (m <= 0) continue;
                    h[hi] -= m; h[lo] += m; moved = true;
                }
            }
            if (!moved) break;
        }
        forAll(h, i) ground_[i] = h[i];
        fill();
    }
    pull_ = 0; samples_ = 0;
}

void Foam::fv::freeVessel::maps(const scalarField& rho, const vectorField& U)
{
    const vectorField& C = mesh_.C(); const scalarField& V = mesh_.V(); const scalar h = mapCell_;
    const boundBox b(mesh_.bounds()); const label nx = label((b.max().x() - b.min().x())/h + 0.5), ny = label((b.max().y() - b.min().y())/h + 0.5), n = nx*ny;
    // Air above the water, added up column by column, gives the water height; then speeds just below it and just over the bed
    scalarField air(n, Zero), near(n, Zero), low(n, Zero), us(n, Zero), vs(n, Zero), ub(n, Zero), vb(n, Zero);
    for (label pass = 0; pass < 2; ++pass)
    {
        forAll(C, k)
        {
            const scalar wide = Foam::cbrt(V[k]/0.4), a = min(rho[k]/rhoW, scalar(1)); const label m = max(label(wide/h + 0.4), 1);   // cells are 0.4 as tall as wide
            for (label p = 0; p < m; ++p) for (label q = 0; q < m; ++q)
            {
                const scalar x = C[k].x() + ((p + 0.5)/m - 0.5)*m*h, y = C[k].y() + ((q + 0.5)/m - 0.5)*m*h;
                const label i = label((x - b.min().x())/h), j = label((y - b.min().y())/h); if (i < 0 || j < 0 || i >= nx || j >= ny) continue;
                const label e = j*nx + i; const scalar v = V[k]/(m*m);
                if (pass == 0) { air[e] += (1 - a)*v/(h*h); continue; }
                if (C[k].z() > air[e] - 1.3) { const scalar w = v*a*a; near[e] += w; us[e] += w*U[k].x(); vs[e] += w*U[k].y(); }
                if (C[k].z() < height(x, y) + 1.1) { const scalar w = v*a; low[e] += w; ub[e] += w*U[k].x(); vb[e] += w*U[k].y(); }
            }
        }
        if (pass == 0) { reduce(air, sumOp<scalarField>()); air = top_ - air; }
    }
    for (scalarField* f : {&near, &low, &us, &vs, &ub, &vb}) reduce(*f, sumOp<scalarField>());
    if (!Pstream::master()) { shown_ = 0; shownTime_ = 0; return; }
    const fileName d(mesh_.time().globalPath()/"vessel"/"maps"); mkDir(d);
    char name[40]; snprintf(name, 40, "%09.3f.bin", mesh_.time().value()); std::ofstream out((d/fileName(name)).c_str(), std::ios::binary);
    const float head[5] = {float(nx), float(ny), float(b.min().x()), float(b.min().y()), float(h)}; out.write(reinterpret_cast<const char*>(head), sizeof(head));
    std::vector<short> s(n); const scalarField* F[5] = {&air, &us, &vs, &ub, &vb}; const scalarField* W[5] = {nullptr, &near, &near, &low, &low};
    auto pack = [&](const scalar v) { return short(min(max(v, scalar(-32.7)), scalar(32.7))*1000); };
    for (label f = 0; f < 5; ++f)
    {
        for (label e = 0; e < n; ++e) s[e] = short(1000*min(max((*F[f])[e]/(W[f] ? (*W[f])[e] + 1e-6 : scalar(1)), scalar(-32)), scalar(32)));
        out.write(reinterpret_cast<const char*>(s.data()), 2*n);
    }
    // The ground itself, and the stress on it in tenths of a kilopascal, averaged since the last map
    for (label f = 0; f < 2; ++f)
    {
        for (label j = 0; j < ny; ++j) for (label i = 0; i < nx; ++i)
        {
            const scalar x = b.min().x() + (i + 0.5)*h, y = b.min().y() + (j + 0.5)*h; const label e = label((y - gy0_)/gd_ + 0.5)*gnx_ + label((x - gx0_)/gd_ + 0.5);
            s[j*nx + i] = pack(f == 0 ? height(x, y) : shown_[e]/max(shownTime_, SMALL)/100);
        }
        out.write(reinterpret_cast<const char*>(s.data()), 2*n);
    }
    shown_ = 0; shownTime_ = 0;
}

void Foam::fv::freeVessel::addSup(const volScalarField& rho, fvMatrix<vector>& eqn, const label)
{
    const label index = mesh_.time().timeIndex();
    if (index != lastIndex_)
    {
        if (lastIndex_ >= 0 || !present_) move(rho, eqn.psi());
        feel(rho, eqn.psi());
        if (mesh_.time().value() >= lastWear_ + 0.25) wear();
        if (mesh_.time().value() >= next_ - 1e-6) { maps(rho, eqn.psi()); next_ += every_; }
        lastIndex_ = index;
    }
    const scalar dt = mesh_.time().deltaTValue(), keelRate = 0;
    const scalarField& V = mesh_.V(); const vectorField& C = mesh_.C();
    scalarField& diag = eqn.diag(); vectorField& source = eqn.source();
    c_ = 0;
    if (mobile_)
    {
        // Cells mostly full of soil hold the water still; a thinner layer only drags on it. Left alone, the eddy viscosity between a still cell and
        // the running water beside it grips about ten times too hard, so there it is set to give the friction of the law of the wall.
        const vectorField& U = eqn.psi();
        scalarField& nut = mesh_.lookupObjectRef<volScalarField>("nut").primitiveFieldRef();
        forAll(s_, i)
        {
            const scalar x = C[i].x(), y = C[i].y(), up = C[i].z() - height(x, y), wide = Foam::cbrt(V[i]/0.4);
            if (up > 2*wide || floorHeight(x, y) > height(x, y) - 1e-3) { if (s_[i] <= 0) continue; }
            else if (s_[i] >= 0.5) nut[i] = 0;
            else
            {
                const scalar e = 1, hx = (height(x + e, y) - height(x - e, y))/(2*e), hy = (height(x, y + e) - height(x, y - e))/(2*e), k = 1/Foam::sqrt(1 + hx*hx + hy*hy);
                const scalar gap = wide*(0.4*k + Foam::sqrt(max(1 - k*k, scalar(0))));       // cell size square to the ground
                if (up*k < 1.1*gap) nut[i] = min(nut[i], 2*sqr(0.4/Foam::log(max(0.5*gap, scalar(0.2))/rough_))*mag(U[i])*gap + 1e-6);
            }
            if (s_[i] <= 0) continue;
            const scalar full = min(max((s_[i] - 0.45)/0.15, scalar(0)), scalar(1)), tall = 0.4*Foam::cbrt(V[i]/0.4);
            diag[i] -= (full/(1 - full + 1e-3)/dt + 0.006*s_[i]*mag(U[i])/tall)*rho[i]*V[i];
        }
    }
    if (!present_) return;
    forAll(c_, i)
    {
        const scalar d = distance(C[i]);
        if (d > smear_) continue;
        const scalar s = d <= 0 ? 1 : 1 - d/smear_;
        const scalar c = s/(1 - s + 1e-3)/dt*rho[i]*V[i];
        w_[i] = vector(u_ - r_*(C[i].y() - y_), v_ + r_*(C[i].x() - x_), keelRate);
        c_[i] = c; diag[i] -= c; source[i] -= c*w_[i];
    }
}
