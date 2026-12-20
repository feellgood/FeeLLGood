#ifndef time_integration_h
#define time_integration_h

#include "config.h"  // gamma0

/** all timing parameters for integrating in time LLG with adaptative time-step and relaxation
 * corrections throught prefactor=f(dt)
 * All the times (t, dt, tf, DTMIN, DTMAX, TAUR) are reduced times \f$ \tau = \gamma_0 t \f$
 * [m/A]: LLG is solved in reduced time. The physical time \f$ t = \tau/\gamma_0 \f$ is only
 * used by the interfaces (settings, applied field expressions, outputs), through get_t_phys() and
 * get_dt_phys(). */
class timing
    {
public:
    /** constructor : fully initializes the timing parameters,
     initial time step initialized with geometric average of DTMIN and DTMAX */
    inline timing(const double _tf, const double _dtmin, const double _dtmax)
        : tf(_tf), DTMIN(_dtmin), DTMAX(_dtmax), TAUR(100. * DTMAX), t(0)
        {
        set_dt(sqrt(DTMIN * DTMAX));
        }

    /** final (reduced) time of the simulation */
    const double tf;

    /** minimum step time for time integrator */
    const double DTMIN;  // 1e-14;

    /** maximum step time for time integrator */
    const double DTMAX;

    /** this prefactor must be synchronized with dt value */
    inline double get_prefactor(void) const { return prefactor; }

    /** getter for (reduced) time step dt */
    inline double get_dt() const { return dt; }

    /** getter for the physical time step [s] */
    inline double get_dt_phys() const { return dt / gamma0; }

    /** setter for time step dt : prefactor is computed from the new dt value to maintain
     * synchronization of dt and prefactor */
    inline void set_dt(const double _dt)
        {
        dt = _dt;
        double t_tilde = _dt / TAUR;
        prefactor = (1. + t_tilde * abs(log( t_tilde)))*THETA*dt;
        }

    /** to perform some second order corrections, an effective \f$ \alpha \f$ is computed here with
     * a piecewise formula, dt is the reduced time step.
     * With \f$ h = u \cdot H_{eff} \f$, the second order term is \f$ dt \, h / 2 \f$:
     * - if \f$ h > 0 \f$, it increases \f$ \alpha \f$ and is added as it is. Bounding it would
     *   make the scheme lose its second order in a strong field, and an undamped precession could
     *   remain.
     * - if \f$ h \le 0 \f$, it decreases \f$ \alpha \f$. It is regularized and bounded, to keep the
     *   effective \f$ \alpha \f$ positive, and so the linear system well posed.
     *
     * damping alpha depends on the Gauss point (especially for absorbing ends) */
    template <int NPI>
    Eigen::Matrix<double,NPI,1> get_alpha_eff(
            const Eigen::Ref<const Eigen::Matrix<double,NPI,1>> alpha_g,
            const Eigen::Ref<Eigen::Matrix<double,NPI,1>> uHeff) const
        {
        Eigen::Matrix<double,NPI,1> a_eff = alpha_g;
        const double r(0.1);

        for(int npi=0;npi<NPI;npi++)
            {
            const double alpha = alpha_g(npi);
            const double M = 2. * alpha * r / dt;
            const double h = uHeff(npi);
            if (h > 0.)
                a_eff(npi) = alpha + dt / 2. * h;
            else
                {
                if (h < -M)
                    a_eff(npi) = alpha/(1.+r);
                else
                    a_eff(npi) = alpha / (1. - dt / (2. * alpha) * h);
                }
            }
        return a_eff;
        }


    /** basic test to know if dt is too small */
    inline bool is_dt_TooSmall() const { return (dt < DTMIN); }

    /** increment time t with time step dt */
    inline void inc_t() { t += dt; }

    /** getter for (reduced) time t */
    inline double get_t() const { return t; }

    /** getter for the physical time [s] */
    inline double get_t_phys() const { return t / gamma0; }

    /** getter for TAUR (in reduced time unit ) */
    inline double get_TAUR() const { return TAUR; }

    /** setter for t */
    inline void set_t(const double _t) { t = _t; }

private:
    /** reduced \f$ \tau_r = 100 DT_{\mathrm{max}} \f$ */
    const double TAUR;

    /** reduced current time of the simulation */
    double t;

    /** reduced time-step */
    double dt;

    /** prefactor for the lumping. It is time dependant. */
    double prefactor;
    };

#endif
