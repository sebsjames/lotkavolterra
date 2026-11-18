/*!
 * A morphologica example; The Lotka-Volterra reaction diffusion population model.
 *
 * Author: Seb James
 */
module;

#include <cstdint>
#include <vector>
#include <array>
#include <sstream>

export module rd_lv;

import rd_base;
import sm.hdfdata;

export namespace sm
{
    /*!
     * Lotka-Volterra Reaction Diffusion system
     */
    template <class F>
    class rd_lv : public sm::rd_base<F>
    {
    public:
        alignas(alignof(std::vector<F>))
        std::vector<F> u;

        alignas(alignof(std::vector<F>))
        std::vector<F> v;

        alignas(F) F a1 = F{1};
        alignas(F) F b1 = F{1};
        alignas(F) F c1 = F{1};
        alignas(F) F a2 = F{1};
        alignas(F) F b2 = F{1};
        alignas(F) F c2 = F{1};

        alignas(F) F D1 = F{0.1};
        alignas(F) F D2 = F{0.1};

        rd_lv() : sm::rd_base<F>() {}
        ~rd_lv() {}

        //! Perform memory allocations, vector resizes and so on.
        void allocate()
        {
            // Always call allocate() from the base class first.
            sm::rd_base<F>::allocate();
            // Resize and zero-initialise the various containers. Note that the size of a
            // 'vector variable' is given by the number of hexes in the hex grid which is
            // a member of this class (via its parent, rd_base)
            this->resize_vector_variable (this->u);
            this->resize_vector_variable (this->v);
        }

        //! Initialise variables and parameters and do any one-time computations
        void init()
        {
            // Initialise u, v with noise
            this->noiseify_vector_variable (this->u, F{0.5}, 1);
            this->noiseify_vector_variable (this->v, F{0.6}, 1);
        }

        //! Save the variables to HDF5.
        void save()
        {
            std::stringstream fname;
            fname << this->logpath << "/dat_";
            fname.width(5);
            fname.fill('0');
            fname << this->stepCount << ".h5";
            sm::hdfdata data(fname.str(), std::ios::out | std::ios::trunc);
            std::stringstream path;
            // The u variables
            path << "/u";
            data.add_contained_vals (path.str().c_str(), this->u);
            // The v variable
            path.str("");
            path.clear();
            path << "/v";
            data.add_contained_vals (path.str().c_str(), this->v);
        }

        void compute_dudt (std::vector<F>& u_, std::vector<F>& dudt)
        {
            std::vector<F> lapu(this->nhex, F{0});
            this->compute_laplace (u_, lapu);
#pragma omp parallel for
            for (std::uint32_t h=0; h<this->nhex; ++h) {
                dudt[h] = this->D1 * lapu[h] + (u_[h] * (a1 - b1 * u_[h] - c1 * v[h]));
            }
        }

        void compute_dvdt (std::vector<F>& v_, std::vector<F>& dvdt)
        {
            std::vector<F> lapv(this->nhex, F{0});
            this->compute_laplace (v_, lapv);
#pragma omp parallel for
            for (std::uint32_t h=0; h<this->nhex; ++h) {
                dvdt[h] = this->D2 * lapv[h] + (v_[h] * (a2 - b2 * v_[h] - c2 * u[h]));
            }
        }

        void step()
        {
            this->stepCount++;

            // 1. 4th order Runge-Kutta computation for u
            {
                // utst: "u at a test point". utst is a temporary estimate for u.
                std::vector<F> utst(this->nhex, F{0});
                std::vector<F> dudt(this->nhex, F{0});
                std::vector<F> K1(this->nhex, F{0});
                std::vector<F> K2(this->nhex, F{0});
                std::vector<F> K3(this->nhex, F{0});
                std::vector<F> K4(this->nhex, F{0});

                // RK Stage 1
                this->compute_dudt (this->u, dudt);
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    K1[h] = dudt[h] * this->dt;
                    utst[h] = this->u[h] + K1[h] * F{0.5} ;
                }

                // RK Stage 2
                this->compute_dudt (utst, dudt);
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    K2[h] = dudt[h] * this->dt;
                    utst[h] = this->u[h] + K2[h] * F{0.5};
                }

                // RK Stage 3
                this->compute_dudt (utst, dudt);
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    K3[h] = dudt[h] * this->dt;
                    utst[h] = this->u[h] + K3[h];
                }

                // RK Stage 4
                this->compute_dudt (utst, dudt);
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    K4[h] = dudt[h] * this->dt;
                }

                /*
                 * Final sum together. This could be incorporated in the for loop for
                 * Stage 4, but I've separated it out for pedagogy.
                 */
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    u[h] += ((K1[h] + 2.0 * (K2[h] + K3[h]) + K4[h])/F{6});
                }
            }

            // 2. 4th order Runge-Kutta computation of v
            {
                // vtst: "v at a test point". vtst is a temporary estimate for v.
                std::vector<F> vtst(this->nhex, F{0});
                std::vector<F> dvdt(this->nhex, F{0});
                std::vector<F> K1(this->nhex, F{0});
                std::vector<F> K2(this->nhex, F{0});
                std::vector<F> K3(this->nhex, F{0});
                std::vector<F> K4(this->nhex, F{0});

                // RK Stage 1
                this->compute_dvdt (this->v, dvdt);
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    K1[h] = dvdt[h] * this->dt;
                    vtst[h] = this->v[h] + K1[h] * F{0.5} ;
                }

                // RK Stage 2
                this->compute_dvdt (vtst, dvdt);
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    K2[h] = dvdt[h] * this->dt;
                    vtst[h] = this->v[h] + K2[h] * F{0.5};
                }

                // RK Stage 3
                this->compute_dvdt (vtst, dvdt);
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    K3[h] = dvdt[h] * this->dt;
                    vtst[h] = this->v[h] + K3[h];
                }

                // RK Stage 4
                this->compute_dvdt (vtst, dvdt);
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    K4[h] = dvdt[h] * this->dt;
                }

                // Final sum together.
#pragma omp parallel for
                for (std::uint32_t h=0; h<this->nhex; ++h) {
                    v[h] += ((K1[h] + F{2} * (K2[h] + K3[h]) + K4[h])/F{6});
                }
            }
        }

    }; // rd_lv

} // namespace
