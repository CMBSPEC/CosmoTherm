//==================================================================================================
// Double Compton pair redistribution for the thermalization solver
//
// gould   : cold pairs with the thermal emission coefficient, no electron exchange
// full_Y  : thermal production and electron exchange, Y shape for the hard photons
// full    : same production and electron exchange, thermal pair matrix for the hard photons
//
// The pair grid uses y=x/r, with r=T_N/Tg. DCpack returns y^3 dn/dtau in units of kappa_N.
// Multiply by r^5 to obtain x^3 dn/dtau in units of kappa at the grid temperature Tg.
//==================================================================================================
class DCpack_pairs
{
    //==============================================================================================
    // Four-point interpolation in ln x. Use the transpose for the electron Jacobian row.
    //==============================================================================================
    struct Stencil
    {
        int first;
        double w[4];

        Stencil(const vector<double> &grid, double x, int buf=0)
        {
            int j=upper_bound(grid.begin(), grid.end(), x)-grid.begin();
            first=clamp(j-2, buf, int(grid.size())-4-buf);
            for(int k=0; k<4; k++)
            {
                w[k]=1.0;
                for(int l=0; l<4; l++) if(l!=k)
                    w[k]*=log(x/grid[first+l])/log(grid[first+k]/grid[first+l]);
            }
            w[1]=1.0-w[0]-w[2]-w[3];
        }

        double operator()(const vector<double> &v) const
        {
            // Interpolate differences to preserve a common temperature shift.
            double a=v[first+1];
            return a+w[0]*(v[first]-a)+w[2]*(v[first+2]-a)+w[3]*(v[first+3]-a);
        }

        void deposit(double value, vector<double> &v) const
        {
            for(int k=0; k<4; k++) v[first+k]+=value*w[k];
        }
    };

    //==============================================================================================
    // DCpack matrix at one radiation temperature theta_N and one ratio r
    //==============================================================================================
    struct PairMatrix
    {
        double theta=-1.0, r=0.0;
        DC_mixing_matrix::Matrix soft, hard;
        vector<double> E, E_soft, E_hard;

        void update(const vector<double> &x, const vector<double> &w, double temperature,
                    double ratio, bool thermal, bool use_Y)
        {
            if(temperature==theta && ratio==r) return;
            vector<double> y=x;
            for(double &v : y) v/=ratio;

            //--------------------------------------------------------------------------------------
            // The common 1/r in the dy weights cancels between input and output bins.
            //--------------------------------------------------------------------------------------
            using namespace DC_mixing_matrix;
            MixingMatrix M;
            compute_mixing_matrix(y, temperature, w, M, 3, thermal ? Mode::full : Mode::gould);
            soft=move(M.M_soft);
            if(!use_Y) hard=move(M.M);

            //--------------------------------------------------------------------------------------
            // Factor out the local emissivity from the soft rows and x^3 G(x) from the hard rows.
            // The temperature columns vanish in the cold limit. Store E/theta_N for interpolation.
            //--------------------------------------------------------------------------------------
            E.resize(x.size());
            E_soft.resize(x.size());
            E_hard.resize(x.size());
            for(size_t i=0; i<x.size(); i++)
            {
                const double K=M.rates[i].H_DC*y[i]/(-expm1(-y[i]));
                const double shape=G_func(x[i]);

                E[i]=M.E[i]/temperature;
                E_soft[i]=K>0.0 ? M.E_soft[i]/(temperature*K) : 0.0;
                E_hard[i]=(M.E[i]-M.E_soft[i])/(temperature*shape);
                for(size_t j=0; j<x.size(); j++)
                {
                    if(!use_Y) hard[i][j]=(hard[i][j]-soft[i][j])/shape;
                    if(K>0.0) soft[i][j]/=K;
                }
            }
            theta=temperature;
            r=ratio;
        }
    };

    //==============================================================================================
    // Grid and temperature cache for one solve
    //==============================================================================================
    const bool thermal, use_Y;
    const int nl, nu;
    vector<double> x, w;
    vector<Stencil> to_pairs, to_solver;
    double number_G=0.0, energy_G=0.0;

    PairMatrix pairs[2][2];
    double theta_old=-1.0, r_old=0.0;
    double weight_r[2], weight_theta;
    int ir, it;

    vector<double> Delta_n_over_G, soft, hard;
    vector<double> E_soft, E_hard, exchange_weight, denergy_dDn;

    //----------------------------------------------------------------------------------------------
    // Adjacent intervals share an endpoint. When a temperature crosses a knot, retain that matrix.
    //----------------------------------------------------------------------------------------------
    const PairMatrix &matrix(int l, int k) const
    { return pairs[(ir+l) & 1][(it+k) & 1]; }

    void update_matrices(const vars_PDE_def &V, double theta, double r)
    {
        if(theta_old==theta && r_old==r) return;

        constexpr int intervals=150;
        constexpr double dtheta=0.03/intervals, dlogr=0.001;
        const double u=log(r)/dlogr+0.5;
        it=min(intervals-1, int(theta/dtheta));
        ir=floor(u);
        weight_r[1]=u-ir;
        weight_r[0]=1.0-weight_r[1];

        // At exactly zero DCpack uses the cold analytic product. Approach zero from above to
        // retain the thermal fit and the limiting E/theta_N in the first interval.
        for(int l=0; l<2; l++)
        {
            const double ratio=exp((ir+l-0.5)*dlogr);
            for(int k=0; k<2; k++)
            {
                const double T=clamp((it+k)*dtheta, 1.e-12, 0.03);
                pairs[(ir+l) & 1][(it+k) & 1].update(x, w, T, ratio, thermal, use_Y);
            }
        }
        weight_theta=(theta-matrix(0,0).theta)/(matrix(0,1).theta-matrix(0,0).theta);
        if(thermal) update_exchange(V, theta, r);
        theta_old=theta;
        r_old=r;
    }

    //==============================================================================================
    // Electron energy exchange. DCpack's E is the energy moment of the complete pair operator.
    // A positive integral of E_i (Theta_e - Delta n_i/G_i) supplies energy to the photons.
    //==============================================================================================
    void update_exchange(const vars_PDE_def &V, double theta, double r)
    {
        fill(denergy_dDn.begin(), denergy_dDn.end(), 0.0);
        const double r2=r*r, r5=r2*r2*r;
        for(size_t i=0; i<x.size(); i++)
        {
            double E=0.0;
            E_soft[i]=E_hard[i]=0.0;
            for(int l=0; l<2; l++) for(int k=0; k<2; k++)
            {
                const double factor=theta*weight_r[l]*(k ? weight_theta : 1.0-weight_theta);
                const PairMatrix &M=matrix(l,k);
                E+=factor*M.E[i];
                E_soft[i]+=factor*M.E_soft[i];
                E_hard[i]+=factor*M.E_hard[i];
            }

            // Transfer the integrated row back to the solver bins once per temperature update.
            exchange_weight[i]=r5*w[i]*E;
            to_pairs[i].deposit(-exchange_weight[i], denergy_dDn);
        }
        for(int i=nl; i<nu; i++) denergy_dDn[i]/=nG_func(V.x[i]/r);
    }

    //==============================================================================================
    // Photon production and redistribution on the pair grid
    //==============================================================================================
    void redistribute(int col)
    {
        fill(soft.begin(), soft.end(), 0.0);
        fill(hard.begin(), hard.end(), 0.0);

        //------------------------------------------------------------------------------------------
        // Only a few pair bins sample any single solver bin in a full photon Jacobian column.
        //------------------------------------------------------------------------------------------
        int first=0, end=x.size();
        if(col>=0)
        {
            while(first<end && Delta_n_over_G[first]==0.0) first++;
            if(first==end) return;
            while(end>first && Delta_n_over_G[end-1]==0.0) end--;
        }

        //------------------------------------------------------------------------------------------
        // Apply both temperature knots together. In Gould the normalized soft rows are independent
        // of theta_N. In full_Y only the production rows are needed.
        //------------------------------------------------------------------------------------------
        for(int l=0; l<2; l++)
        {
            const PairMatrix &lo=matrix(l,0), &hi=matrix(l,1);
            const double a=weight_theta;
            for(size_t i=0; i<x.size(); i++)
            {
                double s=0.0, h=0.0;
                const double *S=lo.soft[i].data(), *T=hi.soft[i].data();
                const int jmin=Delta_n_over_G[i]==0.0 ? first : 0;
                const int jmax=Delta_n_over_G[i]==0.0 ? end : int(x.size());

                if(use_Y)
                {
#ifdef OPENMP_ACTIVATED
#pragma omp simd reduction(+:s)
#endif
                    for(int j=jmin; j<jmax; j++)
                        s+=(S[j]+a*(T[j]-S[j]))*(Delta_n_over_G[j]-Delta_n_over_G[i]);
                }
                else
                {
                    const double *L=lo.hard[i].data(), *H=hi.hard[i].data();
#ifdef OPENMP_ACTIVATED
#pragma omp simd reduction(+:s,h)
#endif
                    for(int j=jmin; j<jmax; j++)
                    {
                        const double diff=Delta_n_over_G[j]-Delta_n_over_G[i];
                        s+=(thermal ? S[j]+a*(T[j]-S[j]) : S[j])*diff;
                        h+=(L[j]+a*(H[j]-L[j]))*diff;
                    }
                }
                soft[i]+=weight_r[l]*s;
                hard[i]+=weight_r[l]*h;
            }
        }
    }

    //==============================================================================================
    // Return the net energy gained by the photons. Compute the occupation rate in the same pass.
    //==============================================================================================
    double evaluate(const vars_PDE_def &V, double Theta_N, const vector<double> &H, double kappa,
                    int col, vector<double> &rate)
    {
        const double r=1.0+Theta_N;
        if(!(nG_func(x.back()/r)>0.0))
            throw domain_error("DCpack redistribution needs a representable blackbody derivative G(x/r).");
        update_matrices(V, V.Th_g*r, r);

        //------------------------------------------------------------------------------------------
        // Measure both perturbations relative to the number-matched blackbody at T_N.
        // For a Jacobian column apply the same linear response to a unit perturbation.
        //------------------------------------------------------------------------------------------
        vector<double> spectrum(V.nx);
        if(col<0)
        {
            for(int i=nl; i<nu; i++)
            {
                const double shift=temperature_shift(V.x[i], -Theta_N/r);
                spectrum[i]=(V.Dnx[i]-shift)/nG_func(V.x[i]/r);
            }
        }
        else if(col<V.nx) spectrum[col]=1.0/nG_func(V.x[col]/r);

        for(size_t i=0; i<x.size(); i++) Delta_n_over_G[i]=to_pairs[i](spectrum);
        redistribute(col);

        //------------------------------------------------------------------------------------------
        // The thermal modes have identical photon production and energy exchange with electrons.
        //------------------------------------------------------------------------------------------
        double gain=0.0;
        if(thermal)
        {
            const double Theta_e=(col<0 ? V.Drho-Theta_N : double(col==V.nx))/r;
            for(size_t i=0; i<x.size(); i++)
            {
                const double imbalance=Theta_e-Delta_n_over_G[i];
                soft[i]+=E_soft[i]*imbalance;
                if(!use_Y) hard[i]+=E_hard[i]*imbalance;
                gain+=exchange_weight[i]*imbalance;
            }
        }

        //------------------------------------------------------------------------------------------
        // Retain local absorption and the H fit at every solver frequency. Only the nonlocal
        // part is interpolated. Both photons must fit on the active grid.
        //------------------------------------------------------------------------------------------
        const double r2=r*r, r5=r2*r2*r;
        double number=0.0, energy=0.0;
        rate.resize(V.nx);
        for(int i=nl; i<nu; i++)
        {
            const Stencil &interp=to_solver[i-nl];
            const double y=V.x[i]/r;
            double production=0.0;
            if(2.0*V.x[i]<x.back() && H[i]!=0.0)
            {
                const double imbalance=interp(soft)+(interp(Delta_n_over_G)-spectrum[i]);
                production=H[i]*y/(-expm1(-y))*imbalance/(kappa*V.Fx.x3[i]);
            }
            const double redistribution=use_Y ? 0.0 : r5*V.Fx.G[i]*interp(hard);
            rate[i]=production+redistribution;
            number+=V.Int_wx2[i]*redistribution;
            energy+=V.Int_wx3[i]*rate[i];
        }

        //------------------------------------------------------------------------------------------
        // Hard redistribution conserves photon number. In full_Y the Y term supplies the entire
        // hard response. With a hard matrix it corrects only the remaining energy moment error.
        //------------------------------------------------------------------------------------------
        const double shift=number/number_G;
        const double excess=energy-shift*energy_G-gain;
        for(int i=nl; i<nu; i++) rate[i]-=shift*V.Fx.G[i]+excess*V.DC_Y[i];
        return gain;
    }

public:
    //==============================================================================================
    // Set up the grid once for this thermalization solve.
    //==============================================================================================
    explicit DCpack_pairs(const vars_PDE_def &V)
    : thermal(V.inputs.initial.DCpack_exchange()), use_Y(V.inputs.initial.DC_treatment=="DCpack:full_Y"),
      nl(V.runflags.buf), nu(V.nx-nl)
    {
        const int n=min(nu-nl, 512);
        if(n<4) throw invalid_argument("DCpack redistribution needs at least four active frequencies.");
        if(!(G_func(V.x[nu-1])>0.0))
            throw domain_error("DCpack redistribution needs a representable blackbody derivative G(x).");

        //------------------------------------------------------------------------------------------
        // Keep the solver grid when possible. On large grids bound the cost of the dense matrix.
        //------------------------------------------------------------------------------------------
        if(n==nu-nl && *min_element(V.Int_w.begin()+nl,V.Int_w.begin()+nu)>0.0)
        {
            x.assign(V.x.begin()+nl, V.x.begin()+nu);
            w.assign(V.Int_w.begin()+nl, V.Int_w.begin()+nu);
        }
        else
        {
            const double step=log(V.x[nu-1]/V.x[nl])/(n-1);
            for(int i=0; i<n; i++) x.push_back(V.x[nl]*exp(i*step));
            x.back()=V.x[nu-1];
            CSpack_weights::Integral_weights_logx(x, w);
        }

        //------------------------------------------------------------------------------------------
        // Prepare the two interpolation directions and the moments of a temperature shift.
        //------------------------------------------------------------------------------------------
        for(double v : x) to_pairs.emplace_back(V.x, v, nl);
        for(int i=nl; i<nu; i++)
        {
            to_solver.emplace_back(x, V.x[i]);
            number_G+=V.Int_wx2[i]*V.Fx.G[i];
            energy_G+=V.Int_wx3[i]*V.Fx.G[i];
        }
        Delta_n_over_G.resize(n);
        soft.resize(n);
        hard.resize(n);
        if(thermal)
        {
            E_soft.resize(n);
            E_hard.resize(n);
            exchange_weight.resize(n);
            denergy_dDn.resize(V.nx);
        }
    }

    //==============================================================================================
    // Add the source or one Jacobian column, including the electron temperature equation.
    //==============================================================================================
    void add_source(vars_PDE_def &V, double *f, int col, int band)
    {
        if(!thermal && col==V.nx) return;
        const double r=1.0+V.Theta_N;
        const double kappa=const_kappa_dc*V.Th_g*V.Th_g*I4_Int_pl;
        if(kappa==0.0) return;
        const double scale=V.dtau_C_dz*kappa;
        const bool photon=nl<=col && col<nu;
        const bool heating=thermal && V.runflags.include_H_DCBR;

        //------------------------------------------------------------------------------------------
        // The banded Newton step keeps local absorption implicit. The electron row is dense and
        // inexpensive because its integral is already tabulated. The residual uses all pair terms.
        //------------------------------------------------------------------------------------------
        if(photon && band)
        {
            const double y=V.x[col]/r;
            if(2.0*V.x[col]<x.back() && V.Gdc[col]!=0.0)
                f[col]-=V.dtau_C_dz*V.Gdc[col]*expm1(y)/V.Fx.x3[col];
            if(heating)
            {
                update_matrices(V, V.Th_g*r, r);
                f[V.nx]+=V.convert_drhog_dz*scale*denergy_dDn[col];
            }
            return;
        }

        //------------------------------------------------------------------------------------------
        // Differentiate the fit, the shifted blackbody, G and both matrix coordinates together.
        // Use a one-sided difference at the upper temperature limit of the DCpack fit.
        //------------------------------------------------------------------------------------------
        double gain;
        vector<double> rate;
        if(col==V.neq-1)
        {
            const double h=1.e-6*r, lo=V.Theta_N-h;
            const double hi=V.Th_g*(r+h)>0.03 ? V.Theta_N : V.Theta_N+h;
            vector<double> H, low;
            DCpack_H_grid(V, 1.0+lo, H);
            const double gain_lo=evaluate(V, lo, H, 1.0, -1, low);
            DCpack_H_grid(V, 1.0+hi, H);
            const double gain_hi=evaluate(V, hi, H, 1.0, -1, rate);
            gain=(gain_hi-gain_lo)/(hi-lo);
            for(int i=nl; i<nu; i++) rate[i]=(rate[i]-low[i])/(hi-lo);
        }
        else
        {
            // Gdc includes kappa. Both coefficient grids include r^5 exactly once.
            gain=evaluate(V, V.Theta_N, V.Gdc, kappa, photon || col==V.nx ? col : -1, rate);
            if(col>V.nx)
            {
                // Ground-state populations enter through Ne for photons and Ne/CV for matter.
                const double dlnNe=(col==V.nx+2 ? -2.0 : -1.0)/V.Xe;
                for(int i=nl; i<nu; i++) rate[i]*=dlnNe;
                if(heating) gain*=dlnNe*(1.0-V.Ne/V.Nb)/(1.0+V.lambda_h);
            }
        }

        //------------------------------------------------------------------------------------------
        // convert_drhog_dz includes the minus sign for the opposite change of matter energy.
        //------------------------------------------------------------------------------------------
        for(int i=nl; i<nu; i++) f[i]+=scale*rate[i];
        if(heating)
        {
            const double heat=V.convert_drhog_dz*scale*gain;
            f[V.nx]+=heat;
            if(col==-1) V.drhodz_em+=heat;
        }
    }
};
