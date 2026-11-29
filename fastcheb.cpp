// C++ standard library
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <filesystem>
#include <optional>
#include <numeric>
#include <unordered_map>
#include <cmath>
#include <tuple>
#include <list>
#include <vector>
#include <algorithm>
#include <iomanip>
#include <Eigen/Dense>

#include "teqp/models/multifluid.hpp"
#include "teqp/models/multifluid_ancillaries.hpp"
#include "teqp/algorithms/VLE_pure.hpp"
#include "teqp/algorithms/critical_pure.hpp"
#include "teqp/derivs.hpp"

// Imports from boost
#include <boost/multiprecision/cpp_bin_float.hpp>
#include "boost/functional/hash.hpp"
using namespace boost::multiprecision;
using my_float_mp = boost::multiprecision::number<boost::multiprecision::cpp_bin_float<100>>;

#include "ChebTools/ChebTools.h"

#include "eos_hash.hpp"
#include "canonical_json.hpp"

extern const std::filesystem::path teqp_datapath{ "../externals/CoolProp" };
extern const std::filesystem::path output_prefix{"../output/"};
extern const std::filesystem::path check_destination{"../outputcheck/"};

using namespace ChebTools;

/**
* @brief This class stores sets of L matrices (because they are a function only of the degree of the expansion)
*
* The L matrix is used to convert from functional values to coefficients, as in \f[ \vec{c} = \mathbf{L}\vec{f} \f]
*/
class LMatrixLibrary {
private:
    std::map<std::size_t, Eigen::MatrixXd> matrices;
    void build(std::size_t N) {
        Eigen::MatrixXd L(N + 1, N + 1); ///< Matrix of coefficients
        for (int j = 0; j <= N; ++j) {
            for (int k = j; k <= N; ++k) {
                double p_j = (j == 0 || j == N) ? 2 : 1;
                double p_k = (k == 0 || k == N) ? 2 : 1;
                L(j, k) = 2.0 / (p_j*p_k*N)*cos((j*EIGEN_PI*k) / N);
                // Exploit symmetry to fill in the symmetric elements in the matrix
                L(k, j) = L(j, k);
            }
        }
        matrices[N] = L;
    }
public:
    /// Get the \f$\mathbf{L}\f$ matrix of degree N
    const Eigen::MatrixXd & get(std::size_t N) {
        auto it = matrices.find(N);
        if (it != matrices.end()) {
            return it->second;
        }
        else {
            build(N);
            return matrices.find(N)->second;
        }
    }
};
static LMatrixLibrary l_matrix_library;

using VectorDyadicSplittingFunction = std::function<std::vector<double>(double)>;

auto vector_factory(const std::size_t N, const VectorDyadicSplittingFunction& func, const double xmin, const double xmax) -> std::vector<ChebyshevExpansion>{
    
    // Get the precalculated Chebyshev-Lobatto nodes
    const Eigen::VectorXd & x_nodes_n11 = get_CLnodes(N);

    // Step 1&2: Grid points functional values (function evaluated at the
    // extrema of the Chebyshev polynomial of order N - there are N+1 of them)
    Eigen::VectorXd fL(N + 1), fR(N+1), fp(N+1);
    for (int k = 0; k <= N; ++k) {
        // The extrema in [-1,1] scaled to real-world coordinates
        double x_k = ((xmax - xmin)*x_nodes_n11(k) + (xmax + xmin)) / 2.0;
        auto funcvals = func(x_k);
        fL(k) = funcvals[0];
        fR(k) = funcvals[1];
        fp(k) = funcvals[2];
    }

    // Step 3: Get coefficients for the L matrix from the library of coefficients
    const Eigen::MatrixXd &L = l_matrix_library.get(N);
    // Step 4: Obtain coefficients from vector - matrix product
    return {ChebyshevExpansion(L*fL, xmin, xmax), ChebyshevExpansion(L*fR, xmin, xmax), ChebyshevExpansion(L*fp, xmin, xmax)};
}

// A convenience function that returns true if the paired expansions have converged
// according to the convergence criterion
template<typename Container = std::vector<std::vector<ChebTools::ChebyshevExpansion>>>
bool are_converged(int Msplit, double tol, const Container& ce, std::size_t i){
    // The convergence criterion is the norm of the last M coefficients relative to
    // the smallest magnitude the function takes on the interval.  Relative to the
    // leading coefficients alone, the criterion bounds the error relative to the
    // interval MEAN, which is far too loose where p and rho'' span decades inside
    // one interval near the triple point (CoolProp/CoolProp#3599: propylene glycol's
    // bottom interval passed with p off by a factor of 8000 at 213 K).  p and rho''
    // increase monotonically and rho' has at most an interior maximum (water near
    // 277 K), so on each interval the smallest magnitude is at an end.
    auto get_err = [Msplit](const ChebTools::ChebyshevExpansion& ce) {
        const double scale = std::min({ce.coef().head(Msplit).norm(),
                                       std::abs(ce.y_Clenshaw(ce.xmin())),
                                       std::abs(ce.y_Clenshaw(ce.xmax()))});
        return ce.coef().tail(Msplit).norm() / scale;
    };
    
    for (auto iexpansion = 0; iexpansion < ce.size(); ++iexpansion){
        // !(err <= tol): a NaN error (non-finite coefficients or endpoint values, or
        // 0/0) is "not converged", never converged
        if (!(get_err(ce[iexpansion][i]) <= tol)){
            return false;
        }
    }
    return true;
};

using Container = std::vector<std::vector<ChebyshevExpansion>>;
using VectorDyadicSplittingCallback = std::function<void(int, const Container&)>;

template<typename Container = std::vector<std::vector<ChebyshevExpansion>>>
auto vectored_dyadic_splitting(const std::size_t N, const VectorDyadicSplittingFunction& func, const double xmin, const double xmax,
    const int M, const double tol, const int max_refine_passes = 8,
    const VectorDyadicSplittingCallback& callback = nullptr,
    const double x_must_converge_below = -1e300, const int max_total_passes = 64) -> Container
{
    // Intervals whose upper end lies below x_must_converge_below keep being refined
    // after max_refine_passes (up to max_total_passes) and must converge; failing
    // that is an error, not a silently returned unconverged interval.  Above it
    // (the near-critical region) max_refine_passes still caps the refinement.
    // The 0.25/0.75 split shrinks the leftmost interval by only 0.75 per pass, so
    // 12 passes leave it 3.2% of the whole range wide (14.6 K for propylene glycol).
    auto must_converge = [&](double xmax_interval) { return xmax_interval < x_must_converge_below; };
    
    // Start off with the full domain from xmin to xmax
    auto vector_expansions = vector_factory(N, func, xmin, xmax);
    Container expansions(vector_expansions.size());
    for (auto i = 0; i < vector_expansions.size(); ++i){
        expansions[i].emplace_back(vector_expansions[i]);
    }

    // Now enter into refinement passes
    for (int refine_pass = 0; refine_pass < std::max(max_refine_passes, max_total_passes); ++refine_pass) {
        bool all_converged = true;
        const bool past_cap = refine_pass >= max_refine_passes;
        // Start at the right and move left because insertions will make the length increase
        for (int iexpansion = static_cast<int>(expansions[0].size())-1; iexpansion >= 0; --iexpansion) {
            if (past_cap && !must_converge(expansions[0][iexpansion].xmax())) { continue; }
            if (!are_converged(M, tol, expansions, iexpansion)) {
                double xmin = expansions[0][iexpansion].xmin();
                double xmax = expansions[0][iexpansion].xmax();
                // A function that never converges (a noise floor) would otherwise split
                // every pass and grow the interval count geometrically before the pass
                // limit; stop at a width no saturation curve needs.
                if (past_cap && (xmax - xmin) < 1e-6*(std::abs(xmin) + std::abs(xmax))) {
                    throw std::runtime_error("Interval [" + std::to_string(xmin) + ", " + std::to_string(xmax)
                        + "] is narrower than 1e-6 relative and still not converged to tol=" + std::to_string(tol));
                }
                // Splitting is required, do a dyadic split
                auto xmid = xmin*0.25 + xmax*0.75;
                std::cout << "s" << std::endl;
                auto newleft = vector_factory(N, func, xmin, xmid);
                auto newright = vector_factory(N, func, xmid, xmax);
                using ArrayType = decltype(newleft[0].coef());

                // Function to check if any coefficients are invalid (evidence of a bad function value)
                auto all_coeffs_ok = [](const ArrayType& v) {
                    for (auto i = 0; i < v.size(); ++i) {
                        if (!std::isfinite(v[i])) { return false; }
                    }
                    return true;
                };
                // Check if any coefficients are invalid, stop if so
                for (auto& expansion: newleft){
                    if (!all_coeffs_ok(expansion.coef())) {
                        throw std::invalid_argument("At least one coefficient is non-finite in new left");
                    }
                }
                for (auto& expansion: newright){
                    if (!all_coeffs_ok(expansion.coef())) {
                        throw std::invalid_argument("At least one coefficient is non-finite in new right");
                    }
                }
                
                for (auto iancillary = 0; iancillary < expansions.size(); ++iancillary){
                    std::swap(expansions[iancillary][iexpansion], newleft[iancillary]);
                    expansions[iancillary].insert(expansions[iancillary].begin() + iexpansion+1, newright[iancillary]);
                }
                
                all_converged = false;
            }
        }
        if (callback != nullptr) {
//            const PairedDyadicSplittingCallback func = callback.value();
            callback(refine_pass, expansions);
        }
        
        if (all_converged) { break; }
    }
    // Fail closed: an unconverged interval below the near-critical region means the
    // fit is not to tolerance there, and must not be written out.
    for (std::size_t i = 0; i < expansions[0].size(); ++i) {
        if (must_converge(expansions[0][i].xmax()) && !are_converged(M, tol, expansions, i)) {
            throw std::runtime_error("Interval [" + std::to_string(expansions[0][i].xmin()) + ", "
                + std::to_string(expansions[0][i].xmax()) + "] did not converge to tol="
                + std::to_string(tol) + " in " + std::to_string(max_total_passes) + " refinement passes");
        }
    }
    return expansions;
};

/// A custom exception class that holds onto the temperature
struct FailedIteration : public std::exception {
    std::string msg;
    double T;
    FailedIteration(double T, const std::string& msg) : T(T), msg(msg) {};
    const char* what() const noexcept override {
        return msg.c_str();
    }
};

/**
 With a range of starting points covering a range of points around the ceritical point given
 by the EOS developers, search for the numerical critical critical point satisfying
 dp/drho|T = 0 and d2p/drho^2|T = 0. There are in some cases multiple solutions to
 these constraints, so apply additional screening to rule out numerical wiggles that
 satisfy the derivative constraints but should be rejected
 */
template<class Model>
auto aggressively_solve_pure_critical(const Model& model, double Tcrit0, double rhocrit0, double fracerr_rho_tol=1e-7){
    
    using tdx = teqp::TDXDerivatives<Model, double, Eigen::ArrayXd>;
    auto molefrac = (Eigen::ArrayXd(1) << 1.0).finished();
    auto R = model.R(molefrac);
    auto Trange = Eigen::ArrayXd::LinSpaced(50, 0.9*Tcrit0, 2*Tcrit0);
    auto rhorange = Eigen::ArrayXd::LinSpaced(50, 0.5*rhocrit0, 2*rhocrit0);
    
    std::vector<double>Tsolns, rhosolns;
    for (auto Tstart: Trange){
        for (auto rhostart: rhorange){
            double Tsoln, rhosoln;
            std::tie(Tsoln, rhosoln) = solve_pure_critical(model, Tstart, rhostart);
            
            if ((Tsoln < Trange.minCoeff()) || (Tsoln > Trange.maxCoeff())){ continue;  }
            if ((rhosoln < rhorange.minCoeff()) || (rhosoln > rhorange.maxCoeff())){ continue;  }
            if (!std::isfinite(Tsoln) || !std::isfinite(rhosoln)){ continue; }
            
            auto get_derivs = [&](double T, double rho){
                auto Ar0n = tdx::template get_Ar0n<3>(model, T, rho, molefrac);
                double Ar00 = Ar0n[0], Ar01 = Ar0n[1], Ar02 = Ar0n[2], Ar03 = Ar0n[3];
                
                double dpdrho = R*T*(1 + 2*Ar01 + Ar02);
                double d2pdrho2 = R*T/rho*(2*Ar01 + 4*Ar02 + Ar03);
                return std::make_tuple(dpdrho, d2pdrho2);
            };
            auto [dpdrho, d2pdrho2] = get_derivs(Tsoln, rhosoln);
            if (std::abs(dpdrho) > 1e-9){ continue; }
            if (std::abs(d2pdrho2) > 1e-9){ continue; }
            
            double drho = 1e-2*rhosoln;
            // dp/drho|T should be positive to the left and right of solution along the isotherm
            // and d2p/drho2|T should change sign on either side of the solution
            auto [dpdrhoR, d2pdrho2R] = get_derivs(Tsoln, rhosoln+drho);
            auto [dpdrhoL, d2pdrho2L] = get_derivs(Tsoln, rhosoln-drho);
            if (dpdrhoL < 0 || dpdrhoR < 0){ continue; }
            if (d2pdrho2L*d2pdrho2R > 0) { continue; }
            
//            std::cout << Tsoln << "," << rhosoln << std::endl;
            Tsolns.push_back(Tsoln);
            rhosolns.push_back(rhosoln);
        }
    }
    Eigen::ArrayXd Tsolns_ = Eigen::Map<Eigen::ArrayXd>(&Tsolns[0], Tsolns.size());
    Eigen::ArrayXd rhosolns_ = Eigen::Map<Eigen::ArrayXd>(&rhosolns[0], rhosolns.size());
    auto stddev = [](Eigen::ArrayXd& vec){ return std::sqrt((vec - vec.mean()).square().sum()/(vec.size()-1)); };
    
    double fracerr_T = stddev(Tsolns_)/Tsolns_.mean();
    double fracerr_rho = stddev(rhosolns_)/rhosolns_.mean();
//    std::cout << stddev(Tsolns_) << "," << Tsolns_.mean() << std::endl;
//    std::cout << stddev(rhosolns_) << "," << rhosolns_.mean() << std::endl;
    
    if (fracerr_T < 1e-10 && fracerr_rho < fracerr_rho_tol){
        return std::make_tuple(Tsolns_.mean(), rhosolns_.mean());
    }
    else{
        throw std::invalid_argument("Could not solve for critical point. There were "+std::to_string(Tsolns_.size())+" solutions and relative log10(std(y)/mean(y)) for T and rho were: "+std::to_string(log10(fracerr_T)) + "," + std::to_string(log10(fracerr_rho)));
    }
}

/** The function to  fit a superancillary function for a given fluid
 
 \note It is thread-safe, so can be run in parallel
 */
void build_superancillaries(const std::string &fluid, const std::filesystem::path &ofpath, const std::filesystem::path &datapath){
    const std::filesystem::path fluid_json_path = datapath / "dev" / "fluids" / (fluid + ".json");
    auto model = teqp::build_multifluid_model({ fluid_json_path.string()}, datapath.string());

    // Build conventional ancillaries
    auto build_ancillaries = [](const auto& c, double Tctrue, double rhoctrue) {
        if (c.redfunc.Tc.size() != 1) {
            throw teqp::InvalidArgument("Can only build ancillaries for pure fluids");
        }
        auto jancillaries = nlohmann::json::parse(c.get_meta()).at("pures")[0].at("ANCILLARIES");
        // Hack the ancillaries to have the true critical point as their reducing point
        jancillaries["rhoL"]["T_r"] = Tctrue;
        jancillaries["rhoL"]["Tmax"] = Tctrue;
        jancillaries["rhoL"]["reducing_value"] = rhoctrue;
        jancillaries["rhoV"]["T_r"] = Tctrue;
        jancillaries["rhoV"]["Tmax"] = Tctrue;
        jancillaries["rhoV"]["reducing_value"] = rhoctrue;
        return teqp::MultiFluidVLEAncillaries(jancillaries);
    };
    
    // Convenience function to get the density derivatives
    auto getdrhodTs = [](const auto& model, double T, double rhoL, double rhoV){
        auto molefrac = (Eigen::ArrayXd(1) << 1.0).finished();
        double R = model.R(molefrac);
        double dpsatdT = dpsatdT_pure(model, T, rhoL, rhoV);
        using tdx = teqp::TDXDerivatives<decltype(model)>;

        auto get_drhodT = [&](double T, double rho){
            double dpdrho = R*T*(1 + 2*tdx::get_Ar01(model, T, rho, molefrac) + tdx::get_Ar02(model, T, rho, molefrac));
            double dpdT = R*rho*(1 + tdx::get_Ar01(model, T, rho, molefrac) - tdx::get_Ar11(model, T, rho, molefrac));
            return -dpdT/dpdrho + dpsatdT/dpdrho;
        };

        return std::make_tuple(get_drhodT(T, rhoL), get_drhodT(T, rhoV));
    };
    
    // The calculation cache for results of calculations
    struct DensitiesType { const my_float_mp rhoL, rhoV, pL, pV, DeltarhocritL, DeltarhocritV; };
    std::unordered_map<double, DensitiesType, boost::hash<double>> densitydb;

    auto j = teqp::load_a_JSON_file(fluid_json_path.string());
    double Tcrit = j.at("STATES").at("critical").at("T"); // Critical temperature, according to the EOS developers
    double rhomolarcrit = j.at("STATES").at("critical").at("rhomolar"); // Critical density, according to the EOS developers
    double Treducing = j.at("EOS")[0].at("STATES").at("reducing").at("T"); // Reducing temperature
//    double rhomolar_reducing = j.at("EOS")[0].at("STATES").at("reducing").at("rhomolar"); // Reducing molar density
    double Ttriple = j.at("STATES").at("triple_liquid").at("T"); // Triple-point (SLV) temperature
    double Tmin_sat = j.at("EOS")[0].at("STATES").at("sat_min_liquid").at("T"); // Minimum saturation temperature
    bool pseudo_pure = j.at("EOS")[0].at("pseudo_pure");
    double R = j.at("EOS")[0].at("gas_constant"); // Gas constant being used

    double Tcrittrue, rhocrittrue;
    if (fluid == "NITROGEN" || fluid == "Nitrogen"){
        std::tie(Tcrittrue, rhocrittrue) = solve_pure_critical(model, Tcrit, rhomolarcrit);
    }
    else if (fluid == "DMC" || fluid == "MXYLENE" || fluid == "DimethylCarbonate" || fluid == "m-Xylene"){
        // Need to relax the tolerance a bit because these ones have multiple critical points
        // The temperature is good, but the densities are not. Maybe this is catastrophic truncation?
        std::tie(Tcrittrue, rhocrittrue) = aggressively_solve_pure_critical(model, Tcrit, rhomolarcrit, 1e-5);
    }
    else{
        std::tie(Tcrittrue, rhocrittrue) = aggressively_solve_pure_critical(model, Tcrit, rhomolarcrit);
    }
    
    using tdxflt = teqp::TDXDerivatives<decltype(model), my_float_mp, Eigen::ArrayX<my_float_mp>>;
    const auto z = (Eigen::ArrayX<my_float_mp>(1) << 1.0).finished();
    auto pcrittrue = rhocrittrue*R*Tcrittrue*(1.0 + tdxflt::get_Ar01<teqp::ADBackends::multicomplex>(model, Tcrittrue, rhocrittrue, z));
    
    auto anc = build_ancillaries(model, Tcrittrue, rhocrittrue);
    
    // Build critical region polynomial for each phase
    // to be used in place of conventional ancillary equation
    Eigen::ArrayXd cLarray, cVarray;
    double critical_polynomial_Theta = 0.01;
    {
        std::vector<double> Thetas, rhoLs, rhoVs;
        double T = Tcrittrue*(1-critical_polynomial_Theta), dT = 0.0, rhoL=anc.rhoL(T), rhoV=anc.rhoV(T);
        double numsteps = 1000, acceleration = 0.5;
        for (auto counter = 0; counter < numsteps; ++counter){
            // Set up the residual function
            teqp::IsothermPureVLEResiduals<decltype(model), my_float_mp, teqp::ADBackends::multicomplex> residual(model, T);
            auto rhovec = teqp::do_pure_VLE_T<decltype(residual), my_float_mp>(residual, rhoL, rhoV, 10).cast<double>();
            rhoL = rhovec[0]; rhoV = rhovec[1];
            auto [drhodTL, drhodTV] = getdrhodTs(model, T, rhoL, rhoV);
            rhoL += drhodTL*dT;
            rhoV += drhodTV*dT;
            T += dT;
            auto Tnew = acceleration*Tcrittrue + (1-acceleration)*T;
            dT = Tnew-T;
            auto Theta = (Tcrittrue-T)/Tcrittrue;
            if (Theta < 1e-10){
                break;
            }
//            std::cout << Theta << "," << rhoL << "," << rhoV << std::endl;
            if (!std::isfinite(rhoL) || !std::isfinite(rhoV) || !std::isfinite(Theta) || rhoL <= rhoV){
                break;
            }
            
            Thetas.push_back(Theta);
            rhoLs.push_back(rhoL);
            rhoVs.push_back(rhoV);
        }
        
        // Solve the least-squares problem for the polynomial coefficients
        auto N = Thetas.size();
        Eigen::MatrixXd A(N,7);
        Eigen::VectorXd bL(N), bV(N);
        for (auto i = 0; i < 7; ++i){
            auto view = (Eigen::Map<Eigen::ArrayXd>(&(Thetas[0]), N)).log();
            A.col(i) = view.pow(i);
        }
        bL = (Eigen::Map<Eigen::ArrayXd>(&(rhoLs[0]), N)-rhocrittrue).log();
        bV = (rhocrittrue-Eigen::Map<Eigen::ArrayXd>(&(rhoVs[0]), N)).log();
        cLarray = A.colPivHouseholderQr().solve(bL).array();
        cVarray = A.colPivHouseholderQr().solve(bV).array();
//        std::cout << cLarray << std::endl;
//        std::cout << cVarray << std::endl;
        
        /////// Code to check the results of the fit
        auto rhoLcheck = ((A*cLarray.matrix()).array()).exp() + rhocrittrue;
        auto rhoVcheck = rhocrittrue - ((A*cVarray.matrix()).array()).exp();
        auto rhoLdev = rhoLcheck/Eigen::Map<Eigen::ArrayXd>(&(rhoLs[0]), N)-1;
        auto rhoVdev = rhoVcheck/Eigen::Map<Eigen::ArrayXd>(&(rhoVs[0]), N)-1;
        std::cout << rhoLdev.abs().mean()*100 << "% (liq) for critical ancillary for " << fluid << std::endl;
        std::cout << rhoVdev.abs().mean()*100 << "% (vap) for critical ancillary for " << fluid << std::endl;
    }
    
    // Get the Brho values for each phase at a specified value of T far enough
    // from the critical point to allow VLE calcs to succeed, but close enough to get
    // the right scaling behavior
    auto calc_Brhos = [&](double T){
        auto Theta = (Tcrittrue-T)/Tcrittrue;
        auto rhoLrhoV = pure_VLE_T(model, T, anc.rhoL(T), anc.rhoV(T), 10);
        return std::make_tuple((rhoLrhoV[0]-rhocrittrue)/sqrt(Theta), (rhoLrhoV[1]-rhocrittrue)/sqrt(Theta));
    };
    double BrhoL, BrhoV;
    std::tie(BrhoL, BrhoV) = calc_Brhos(Tcrittrue*(1-0.001));

//    if (pseudo_pure) {
//        return std::make_tuple(std::vector<ChebTools::ChebyshevExpansion>{}, nlohmann::json{});
//    }
    
    struct CriticalEstimation {
        double Brho, beta, Tcrittrue, rhocrittrue;
        double operator ()(double T){ return rhocrittrue + Brho*pow((Tcrittrue-T)/Tcrittrue, beta); }
    };
    std::optional<CriticalEstimation> last_estimationL, last_estimationV;
    
    // A function to get the co-existing densities and pressure for a given value of temperature
    VectorDyadicSplittingFunction get_VLE_values = [&](double T) -> std::vector<double>{
        if (std::abs(T / Tcrittrue - 1) < 1e-14) {
            return {rhocrittrue, rhocrittrue, static_cast<double>(pcrittrue)};
        }
        else if (densitydb.count(T) == 0) { // If not in cache...
            // Do the calculation and store in cache
            
            auto Theta = (Tcrittrue-T)/Tcrittrue;
            
            // Set up the residual function
            teqp::IsothermPureVLEResiduals<decltype(model), my_float_mp, teqp::ADBackends::multicomplex> residual(model, T);
            decltype(teqp::do_pure_VLE_T<decltype(residual), my_float_mp>(residual, 1.0, 1.0, 10)) rhovec;
            
            auto x = log(Theta);
            auto rhoLpoly = rhocrittrue + exp(cLarray[0] + cLarray[1]*x + cLarray[2]*pow(x, 2) + cLarray[3]*pow(x, 3) + cLarray[4]*pow(x, 4) + cLarray[5]*pow(x, 5) + cLarray[6]*pow(x, 6));
            auto rhoVpoly = rhocrittrue - exp(cVarray[0] + cVarray[1]*x + cVarray[2]*pow(x, 2) + cVarray[3]*pow(x, 3) + cVarray[4]*pow(x, 4) + cVarray[5]*pow(x, 5) + cVarray[6]*pow(x, 6));
            
            // Try to just do the iteration, let's hope this will work
            if (Theta < critical_polynomial_Theta){
                // Use a polynomial fit to the density in the critical region as starting densities
                rhovec = teqp::do_pure_VLE_T<decltype(residual), my_float_mp>(residual, rhoLpoly, rhoVpoly, 10);
            }
            else{
                // Use the conventional ancillary functions as the starting densities
                rhovec = teqp::do_pure_VLE_T<decltype(residual), my_float_mp>(residual, anc.rhoL(T), anc.rhoV(T), 10);
            }
            
            bool bad_solution = false;
            if (!std::isfinite(static_cast<double>(rhovec[0])) || rhovec[1] >= rhovec[0] || rhovec[0] < 0){
                bad_solution = true;
            }
            
            // Now we see if an error has occurred
            if (bad_solution) {
//                double rhoLanc = anc.rhoL(T), rhoVanc = anc.rhoV(T);
//                std::cout << rhoLanc << "," << rhoLextrap << "," << rhoVanc << "," << rhoVextrap << std::endl;
                
                if (Theta < critical_polynomial_Theta){
                    // The first fallback method is an extrapolation based on the closest converged expansion to the critical point
                    if (!std::isfinite(static_cast<double>(rhovec[0])) || rhovec[1] >= rhovec[0] || rhovec[0] < 0){
                        // And if that doesn't work, we use the critical extrapolation formula based on the expansion closest
                        // to the critical point that is fully converged
                        if (last_estimationL && last_estimationV){
                            double rhoLextrap = last_estimationL.value()(T), rhoVextrap = last_estimationV.value()(T);
                            rhovec = teqp::do_pure_VLE_T<decltype(residual), my_float_mp>(residual, rhoLextrap, rhoVextrap, 10);
                        }
                        else{
                            throw FailedIteration(T, "last_estimation not available @T="+std::to_string(T)+". Tcrittrue is "+std::to_string(Tcrittrue)+" K");
                        }
                    }
                }
                else{
                    throw FailedIteration(T, "Iteration failed below the polynomial @T="+std::to_string(T)+". Tcrittrue is "+std::to_string(Tcrittrue)+" K");
                }
                
                if (static_cast<double>(rhovec[0]) < 0 || (static_cast<double>(rhovec[0]) < static_cast<double>(rhovec[1]))){
                    throw FailedIteration(T, "Iteration failed @T="+std::to_string(T)+". Tcrittrue is "+std::to_string(Tcrittrue)+" K");
                }
                if (!std::isfinite(static_cast<double>(rhovec[0]))){
                    throw FailedIteration(T, "Iteration invalid liquid density @T="+std::to_string(T)+". Tcrittrue is "+std::to_string(Tcrittrue)+" K");
                }
            }
            // Calculate the pressures in each phase
            using tdxflt = teqp::TDXDerivatives<decltype(model), my_float_mp, Eigen::ArrayX<my_float_mp>>;
            const auto z = (Eigen::ArrayX<my_float_mp>(1) << 1.0).finished();
            auto pL = rhovec[0]*R*T*(1.0 + tdxflt::get_Ar01<teqp::ADBackends::multicomplex>(model, T, rhovec[0], z));
            auto pV = rhovec[1]*R*T*(1.0 + tdxflt::get_Ar01<teqp::ADBackends::multicomplex>(model, T, rhovec[1], z));
            // We have a good solution, store it in the database
            densitydb.insert(std::make_pair(T, DensitiesType{ rhovec[0], rhovec[1], pL, pV, rhocrittrue+BrhoL*pow(Theta, 0.5), rhocrittrue + BrhoV*pow(Theta, 0.5) }));
        }
        // Now we obtain values from the database
        auto d = densitydb.at(T); // Retrieve from cache
        // Fit p from the vapor side.  At low reduced temperature the liquid-side
        // p = rho'RT(1+Ar01) amplifies an error in rho' by rho'(dp/drho')/p, about 1e12
        // for propylene glycol at 213 K, so pL carried a smooth 1.2e-4 error there;
        // the near-ideal vapor side passes the error in rho'' through unamplified.
        return {static_cast<double>(d.rhoL), static_cast<double>(d.rhoV), static_cast<double>(d.pV)};
    };

    double Tmin = std::max(Ttriple, Tmin_sat), Tmax = Tcrittrue, tol = 1e-12;
    int N = 12, Msplit = 3, max_refine_passes = 12;
    
    std::vector<Container> last_good_exsL, last_good_exsV;
    
    // This callback function is called after each pass of refinement, to allow you to monitor the process,
    // or in this case, store diagnostic information about the last good expansion
    VectorDyadicSplittingCallback callback = [&last_good_exsL, &last_good_exsV, &last_estimationL, &last_estimationV, Msplit, tol, &BrhoL, &BrhoV, &Tcrittrue, &rhocrittrue, &model, &getdrhodTs](
      int num_pass, const Container& expansions)
    {
        std::cout << ".";
//        last_good_exsL = exsA;

        double T, rhoL, rhoV;

        // Work backwards since we start at the critical point
        for (int k = static_cast<int>(expansions[0].size())-1; k >= 0; --k) {
            // If is converged, stop, this is the one we seek
            auto ceL = expansions[0][k];
            auto ceV = expansions[1][k];
            if (are_converged(Msplit, tol, expansions, k)){
                T = ceL.xmax();
                auto Theta = (Tcrittrue-T)/Tcrittrue;
                rhoL = ceL.y_Clenshaw(T);
                rhoV = ceV.y_Clenshaw(T);
                // Find the curve for the critical region to be used for estimation
                double deltarhoL = rhoL-rhocrittrue;
                double deltarhoV = rhoV-rhocrittrue;
                auto [drhoLdT, drhoVdT] = getdrhodTs(model, T, rhoL, rhoV);
                double betaL = Theta/(-1/Tcrittrue)*drhoLdT/deltarhoL;
                double betaV = Theta/(-1/Tcrittrue)*drhoVdT/deltarhoV;
                auto BrhoL = deltarhoL/pow(Theta, betaL);
                auto BrhoV = deltarhoV/pow(Theta, betaV);
//                std::cout << T << ";" << rhoL << ";" << rhoV << ";" << deltarhoL << ";" << betaL << ";" << BrhoL << std::endl;
                last_estimationL = CriticalEstimation{BrhoL, betaL, Tcrittrue, rhocrittrue};
                last_estimationV = CriticalEstimation{BrhoV, betaV, Tcrittrue, rhocrittrue};
                break;
            }
        }
    };
    
    // Here we drive the fitting, using the custom dyadic splitting function
    // developed in this work
    Container exps;
    try {
        exps = vectored_dyadic_splitting(
            N,
            get_VLE_values,
            Tmin, Tmax, Msplit, tol, max_refine_passes, callback,
            Tcrittrue*(1-critical_polynomial_Theta)
        );
    }
    catch (FailedIteration&f) {
        if (f.T > (1-1e-9)*Tmax){
//            exps = last_good_exs;
        }
        else {
            throw;
        }
    }
    std::cout << std::endl;
    
    // Write out the expansions, metadata, and
    // anything else to the output file
    // in JSON format
    auto tovec = [](const Eigen::ArrayXd& a) {
        std::vector<double> z(a.size());
        for (auto i = 0; i < a.size(); ++i) { z[i] = a[i]; }
        return z;
    };
    nlohmann::json jcrit_anc = {
        { "cL", tovec(cLarray) },
        { "cV", tovec(cVarray) },
        { "Tc / K", Tcrittrue },
        { "rhoc / mol/m^3", rhocrittrue },
        { "Theta_min", critical_polynomial_Theta},
        { "_note", R"(coefficients are for the function like ln(|rho^A-rhoc|) = sum_i c_i ln(Theta)^i with Theta=(Tc-T)/Tc)" }
    };
    nlohmann::json meta = {
        { "Tcrit / K", Tcrit },
        { "Tcrittrue / K", Tcrittrue },
        { "Treducing / K", Treducing },
        { "Ttriple / K", Ttriple },
        { "rhocrittrue / mol/m^3", rhocrittrue },
        { "BrhoL / mol/m^3", BrhoL },
        { "BrhoV / mol/m^3", BrhoV },
        { "gas_constant / J/mol/K", R }
    };
    
    // Prune non-monotone pressure intervals that can arise from poor VLE convergence
    // very close to the critical point.  A pressure interval is flagged as bad if its
    // minimum sampled value is lower than the last good interval's maximum pressure
    // (i.e. the function has "gone backwards"), which would make the inverse T(p) ill-posed.
    // We scan from the lowest-temperature interval upward; the first bad interval and
    // everything above it is dropped from all three property arrays.
    {
        int first_bad = static_cast<int>(exps[0].size()); // default: keep everything
        double p_running_max = -1.0;
        const int Ncheck = 200; // sample points per interval for the monotonicity test
        for (int j = 0; j < static_cast<int>(exps[2].size()); ++j) {
            auto& expp = exps[2][j];
            double pmin_j = expp.y_Clenshaw(expp.xmin());
            double pmax_j = expp.y_Clenshaw(expp.xmax());
            bool nonmono = false;
            // Check interior of the interval
            for (int k = 0; k <= Ncheck; ++k) {
                double T_k = expp.xmin() + (expp.xmax() - expp.xmin()) * k / Ncheck;
                double p_k = expp.y_Clenshaw(T_k);
                if (p_k < p_running_max - 1.0) { // allow 1 Pa tolerance for rounding
                    nonmono = true;
                    break;
                }
                p_running_max = std::max(p_running_max, p_k);
            }
            if (nonmono) {
                first_bad = j;
                break;
            }
        }
        if (first_bad < static_cast<int>(exps[0].size())) {
            std::cout << "Pruning " << (exps[0].size() - first_bad)
                      << " non-monotone near-critical interval(s) starting at index "
                      << first_bad << " (T=" << exps[0][first_bad].xmin() << " K)\n";
            for (auto& prop_exps : exps) {
                prop_exps.erase(prop_exps.begin() + first_bad, prop_exps.end());
            }
        }
    }

    // Collect all the expansions
    nlohmann::json jexpansionsrhoL = nlohmann::json::array(),
                   jexpansionsrhoV = nlohmann::json::array(),
                   jexpansionsp = nlohmann::json::array();

    for (auto j = 0; j < exps[0].size(); ++j) {
        auto& exrhoL = exps[0][j];
        auto& exrhoV = exps[1][j];
        auto& expp = exps[2][j];
        jexpansionsrhoL.push_back({
            {"coef", tovec(exrhoL.coef())},
            {"xmin", exrhoL.xmin()},
            {"xmax", exrhoL.xmax()},
        });
        jexpansionsrhoV.push_back({
            {"coef", tovec(exrhoV.coef())},
            {"xmin", exrhoV.xmin()},
            {"xmax", exrhoV.xmax()},
        });
        jexpansionsp.push_back({
            {"coef", tovec(expp.coef())},
            {"xmin", expp.xmin()},
            {"xmax", expp.xmax()},
        });
    }
    nlohmann::json jo = {
        {"meta", meta},
        {"crit_anc", jcrit_anc},
        {"jexpansions_rhoL", jexpansionsrhoL},
        {"jexpansions_rhoV", jexpansionsrhoV},
        {"jexpansions_p", jexpansionsp},
        {"source_eos_hash", eos_fnv1a_hex(j.at("EOS")[0])},
    };
    // Stream the output into the file you specified
    std::ofstream ofs(ofpath); ofs << jo.dump(2);
    
    std::cout << exps[0].size() << " expansions" << std::endl;
}

/**
\brief Check the superancillaries
 
 This obtains the degree-doubled nodes for each expansions in the superancillary, and carries out a VLE calculation at the given point.  An output JSON data structure is written to file at the specified location
 
 \param fluid The FLD name coming from REFPROP
 \param input_file_path The path to the superancillaries to be loaded from, in JSON format
 \param outfile The path to the file to be written by this file
 */
/// Largest |SA/mp - 1| a check may report for p, rho' or rho'' below
/// check_Tr_max * Tcrittrue.  Above it the critical region is excluded.
constexpr double check_max_deviation = 1e-13;
constexpr double check_Tr_max = 0.99;

/**
 Throw unless every check row below check_Tr_max * Tcrittrue agrees with the
 extended-precision VLE to check_max_deviation.  A row that failed to solve
 (errmsg) below that temperature also fails, and so does a check with no rows
 there at all: a gate must not pass for lack of data.
 */
void enforce_check_accuracy(const std::string& fluid, const nlohmann::json& check) {
    auto sci = [](double x) { std::ostringstream o; o << std::scientific << std::setprecision(2) << x; return o.str(); };
    const double Tc = check.at("meta").at("Tcrittrue / K").get<double>();
    double worst = 0, T_worst = 0, T_max_checked = 0;
    bool any_nonfinite = false;
    std::size_t nrows = 0, nfailed = 0;
    for (const auto& row : check.at("data")) {
        const double T = row.at("T / K").get<double>();
        T_max_checked = std::max(T_max_checked, T);
        if (T > check_Tr_max * Tc) { continue; }
        ++nrows;
        if (row.contains("errmsg")) { ++nfailed; continue; }
        const double p = row.at("p(SA) / Pa").get<double>() / row.at("p(mp) / Pa").get<double>();
        for (double ratio : {p, row.at("rho'(SA)/rho'(mp)").get<double>(), row.at("rho''(SA)/rho''(mp)").get<double>()}) {
            const double dev = std::abs(ratio - 1);
            // A NaN must not be overwritten by a later finite deviation: track it apart
            if (!std::isfinite(dev)) { any_nonfinite = true; T_worst = T; continue; }
            if (dev > worst) { worst = dev; T_worst = T; }
        }
    }
    // Coverage: a fit truncated below 0.99 Tc (e.g. by the non-monotone pruning) must
    // not pass by checking only the range it kept
    const bool covered = T_max_checked > check_Tr_max * Tc;
    if (nrows == 0 || nfailed > 0 || any_nonfinite || !covered || !(worst <= check_max_deviation)) {
        throw std::runtime_error(fluid + ": check FAILED below " + std::to_string(check_Tr_max) + " Tc: "
            + std::to_string(nrows) + " rows, " + std::to_string(nfailed) + " failed to solve, "
            + (any_nonfinite ? "a non-finite ratio, " : "") + (covered ? "" : "no row above the limit, ")
            + "worst |SA/mp-1| = " + sci(worst) + " at T = " + std::to_string(T_worst) + " K (limit "
            + sci(check_max_deviation) + ")");
    }
    std::cout << fluid << ": check passed, worst |SA/mp-1| = " << worst << " at T = " << T_worst << " K\n";
}

void check_superancillaries(const std::string& fluid, const std::filesystem::path& input_file_path, const std::filesystem::path& outfile, const std::filesystem::path& datapath) {
    const std::filesystem::path fluid_json_path = datapath / "dev" / "fluids" / (fluid + ".json");
    auto model = teqp::build_multifluid_model({ fluid_json_path.string()}, datapath.string());

    auto get_collection = [](const std::filesystem::path & expansion_file) {
        const nlohmann::json jfile = teqp::load_a_JSON_file(expansion_file.string());
        auto parser_ = [&](const auto& key){
            std::vector<ChebTools::ChebyshevExpansion> o;
            for (const auto& ex : jfile.at(key)) {
                o.emplace_back(ex.at("coef").template get<std::vector<double>>(), ex.at("xmin"), ex.at("xmax"));
            }
            return ChebTools::ChebyshevCollection(o);
        };
        
        return std::make_tuple(parser_("jexpansions_rhoL"), parser_("jexpansions_rhoV"), parser_("jexpansions_p"));
    };

    auto db = nlohmann::json::array();

    // Load expansions from file for liquid and vapor
    auto [ccL, ccV, ccp] = get_collection(input_file_path);
    auto& ccL_ = ccL, ccV_ = ccV;
    auto meta = teqp::load_a_JSON_file(input_file_path.string())["meta"];
    double Tcrittrue = meta.at("Tcrittrue / K");
    double R = meta.at("gas_constant / J/mol/K");
    double rhocrittrue = meta.at("rhocrittrue / mol/m^3");
    
    auto get_degreedoubled_nodes = [&]() {
        std::vector<double> x;
        for (auto cc : { ccL_ }) {
            for (auto& ex : cc.get_exps()) {
                auto N = ex.coef().size() - 1;
                auto nodes_doubled = ChebTools::ChebyshevExpansion::factory(2*N, [](double x) { return x; }, ex.xmin(), ex.xmax()).get_nodes_realworld();
                for (auto& n : nodes_doubled) {
                    x.push_back(n);
                }
            }
        }
        std::sort(x.begin(), x.end());
        return x;
    };

    // Collect all the nodes from the expansions, and their degree-doubled in-between nodes
    std::vector<double> Tnodes = get_degreedoubled_nodes();
    
    for (auto T : Tnodes) {
        try {
            double Theta = (Tcrittrue-T)/Tcrittrue;
            
            double rhoSAL = ccL(T);
            double rhoSAV = ccV(T);
            double pSA = ccp(T);
            
            Eigen::ArrayXd rhovec;
            if (std::abs(T - Tcrittrue) > 1e-14 && T < ccL.get_exps().back().xmax() && T < ccV.get_exps().back().xmax()) {
                teqp::IsothermPureVLEResiduals<decltype(model), my_float_mp, teqp::ADBackends::multicomplex> residual(model, T);
                rhovec = teqp::do_pure_VLE_T<decltype(residual), my_float_mp>(residual, rhoSAL*(1+1e-5), rhoSAV*(1-1e-5), 10).cast<double>();
                if (!std::isfinite(rhovec[0]) || !std::isfinite(rhovec[1])) {
                    throw FailedIteration(T, "Iteration failed @T=" + std::to_string(T) + " K for " + fluid + ". Tcrittrue is " + std::to_string(Tcrittrue) + " K.");
                }
            }
            else {
                rhovec = (Eigen::Array2d() << rhocrittrue, rhocrittrue).finished();
            }
            if (rhovec.size() != 2) {
                std::cout << "rhovec is not 2 elements in length" << std::endl;
            }
            
            // Calculate the pressures in each phase
            using tdxflt = teqp::TDXDerivatives<decltype(model), my_float_mp, Eigen::ArrayX<my_float_mp>>;
            const auto z = (Eigen::ArrayX<my_float_mp>(1) << 1.0).finished();
            // Pressure from the VAPOR density.  rhovec was rounded to double above, and
            // on the liquid side p = rho'RT(1+Ar01) cancels to 1e-9 near the triple point:
            // one ulp in rho' times the liquid's dp/drho is ~1e-4 relative at 2e-4 Pa
            // (propylene glycol, 213 K), which swamps the SA error being checked.  The
            // vapor side is near-ideal, so an ulp in rho'' is an ulp in p.
            auto pmp = static_cast<double>(rhovec[1]*R*T*(1.0 + tdxflt::get_Ar01<teqp::ADBackends::multicomplex>(model, T, rhovec[1], z)));
            
            db.push_back(nlohmann::json{
                {"T / K", T},
                {"rho'(SA) / mol/m^3", rhoSAL},
                {"rho'(mp) / mol/m^3", rhovec[0]},
                {"rho'(SA)/rho'(mp)", rhoSAL/rhovec[0]},
                {"rho''(SA) / mol/m^3", rhoSAV},
                {"rho''(mp) / mol/m^3", rhovec[1]},
                {"rho''(SA)/rho''(mp)", rhoSAV/rhovec[1]},
                {"p(mp) / Pa", pmp},
                {"p(SA) / Pa", pSA},
                {"p(SA)/p(mp)", pSA/pmp}
            });
        }
        catch (FailedIteration& f) {
            if (f.T > 0.9999 * Tcrittrue) {

            }
            else {
                std::cout << f.msg << std::endl;
            }
            db.push_back(nlohmann::json{
                {"T / K", T},
                {"errmsg", f.msg}
            });
        }
        catch(std::exception& e){
            std::cout << e.what() << std::endl;
            db.push_back(nlohmann::json{
                {"T / K", T},
                {"errmsg", e.what()}
            });
        }
    }
    
    // Return results
    nlohmann::json jo = {
        {"meta", meta},
        {"data", db}
    };
    std::ofstream ofs(outfile); ofs << jo.dump(2);
    // Gate after writing, so a failing check file is still there to inspect
    enforce_check_accuracy(fluid, jo);
}

/**
\brief Inject the generated superancillary block (and per-temperature check
       points) back into the CoolProp fluid JSON at EOS[0].SUPERANCILLARY.

 The destination file is loaded with ordered_json so that existing top-level
 key ordering is preserved (minimal diff). The source_eos_hash in the
 expansion file must match the current structural hash of EOS[0] — if it
 does not, the function refuses unless `force` is true. If the rewritten
 file would be byte-identical to what is already on disk, the file is not
 touched at all (idempotent, no spurious mtime bumps).

 \param fluid        Fluid stem name (e.g. "Argon")
 \param exps_path    Path to {fluid}_exps.json from `fitcheb fit`
 \param check_path   Path to {fluid}_check.json from `fitcheb check`
 \param fluid_json_path Path to CoolProp's dev/fluids/{fluid}.json (modified in place)
 \param force        If true, inject even when source_eos_hash disagrees
 */
void inject_superancillary(const std::string& fluid,
                           const std::filesystem::path& exps_path,
                           const std::filesystem::path& check_path,
                           const std::filesystem::path& fluid_json_path,
                           bool force,
                           const std::vector<double>& thetas)
{
    auto require = [&](const std::filesystem::path& p, const std::string& what) {
        if (!std::filesystem::exists(p)) {
            throw std::runtime_error(fluid + ": " + what + " not found at " + p.string());
        }
    };
    require(exps_path,       "expansions file (run `fitcheb fit`)");
    require(check_path,      "check file (run `fitcheb check`)");
    require(fluid_json_path, "destination fluid JSON");

    auto read_file = [](const std::filesystem::path& p) {
        std::ifstream ifs(p);
        std::stringstream ss; ss << ifs.rdbuf();
        return ss.str();
    };

    const std::string exps_text  = read_file(exps_path);
    const std::string check_text = read_file(check_path);
    const std::string dest_text  = read_file(fluid_json_path);

    const auto exps  = nlohmann::json::parse(exps_text);
    const auto check = nlohmann::json::parse(check_text);

    // Preserve destination key ordering by using ordered_json
    auto dest = nlohmann::ordered_json::parse(dest_text);

    if (!dest.contains("EOS") || !dest["EOS"].is_array() || dest["EOS"].empty()) {
        throw std::runtime_error(fluid + ": destination has no EOS[0] to inject into");
    }

    // Hash EOS[0] with a sorted-map json (hash contract requires sorted walk).
    // Round-trip through dump()/parse() so ordered_json's preserved ordering
    // does not leak into the hash.
    const auto eos0_sorted = nlohmann::json::parse(dest["EOS"][0].dump());
    const std::string current_hash = eos_fnv1a_hex(eos0_sorted);
    const std::string expected_hash = exps.value("source_eos_hash", std::string{});

    if (expected_hash.empty()) {
        throw std::runtime_error(fluid + ": expansion file is missing source_eos_hash "
                                 "(regenerate with a current `fitcheb fit`)");
    }
    if (current_hash != expected_hash && !force) {
        throw std::runtime_error(
            fluid + ": source_eos_hash mismatch — EOS[0] in " + fluid_json_path.string() +
            " hashes to " + current_hash + " but expansions were fit against " + expected_hash +
            ". Run `fitcheb fit -f " + fluid + "` to regenerate, or pass --force to inject anyway.");
    }
    // Never ship an expansion whose check failed; --force does not bypass this.
    enforce_check_accuracy(fluid, check);

    // Downsample check_points to (at most) len(thetas) rows, one per Theta value.
    // Theta = (Tcrittrue - T) / Tcrittrue; we pick the row whose T is closest to
    // Tcrittrue * (1 - theta) for each requested theta — mirrors pick_rows() from
    // CoolProp/dev/scripts/inject_superanc_check_points.py.
    const auto& all_data = check.at("data");
    double Tcrittrue_check = check.at("meta").at("Tcrittrue / K").get<double>();
    const std::size_t N = all_data.size();

    // Collect temperatures for nearest-neighbour search
    std::vector<double> Ts;
    Ts.reserve(N);
    for (const auto& row : all_data) {
        Ts.push_back(row.at("T / K").get<double>());
    }

    auto nearest_idx = [&](double target) -> std::size_t {
        std::size_t best = 0;
        double best_dist = std::abs(Ts[0] - target);
        for (std::size_t i = 1; i < N; ++i) {
            double d = std::abs(Ts[i] - target);
            if (d < best_dist) { best_dist = d; best = i; }
        }
        return best;
    };

    // Always lead with the lowest checked temperature (the bottom of the range, at or
    // near the triple point).  The Theta defaults never reach below 0.5 Tc, so the
    // stored points could not see propylene glycol's bottom interval, which was off
    // by a factor of 8000 at 213 K (CoolProp/CoolProp#3599).
    std::vector<std::size_t> picks;
    picks.push_back(static_cast<std::size_t>(std::min_element(Ts.begin(), Ts.end()) - Ts.begin()));
    for (double theta : thetas) {
        const std::size_t idx = nearest_idx(Tcrittrue_check * (1.0 - theta));
        if (std::find(picks.begin(), picks.end(), idx) == picks.end()) { picks.push_back(idx); }
    }

    nlohmann::json check_points = nlohmann::json::array();
    for (std::size_t idx : picks) {
        const auto& row = all_data[idx];

        // Only pass through the keys that CoolProp's loader expects.
        // If the check file pre-dates the p(SA)/p(mp) column (Bug 3), derive it.
        nlohmann::json pt;
        pt["T / K"]                  = row.at("T / K");
        pt["p(mp) / Pa"]             = row.at("p(mp) / Pa");
        if (row.contains("p(SA)/p(mp)")) {
            pt["p(SA)/p(mp)"]        = row.at("p(SA)/p(mp)");
        } else {
            pt["p(SA)/p(mp)"]        = row.at("p(SA) / Pa").get<double>()
                                       / row.at("p(mp) / Pa").get<double>();
        }
        pt["rho'(mp) / mol/m^3"]     = row.at("rho'(mp) / mol/m^3");
        pt["rho'(SA)/rho'(mp)"]      = row.at("rho'(SA)/rho'(mp)");
        pt["rho''(mp) / mol/m^3"]    = row.at("rho''(mp) / mol/m^3");
        pt["rho''(SA)/rho''(mp)"]    = row.at("rho''(SA)/rho''(mp)");
        check_points.push_back(std::move(pt));
    }

    // Build the SUPERANCILLARY block in deterministic alphabetical order so
    // repeated injects are byte-stable regardless of input file ordering.
    nlohmann::ordered_json sa;
    sa["check_points"]      = std::move(check_points);
    sa["crit_anc"]          = exps.at("crit_anc");
    sa["jexpansions_p"]     = exps.at("jexpansions_p");
    sa["jexpansions_rhoL"]  = exps.at("jexpansions_rhoL");
    sa["jexpansions_rhoV"]  = exps.at("jexpansions_rhoV");
    sa["meta"]              = exps.at("meta");
    sa["source_eos_hash"]   = force ? current_hash : expected_hash;

    dest["EOS"][0]["SUPERANCILLARY"] = std::move(sa);

    // CoolProp's fluid files are Python json.dumps(indent=2), which nlohmann's
    // dump(2) does not reproduce (float digits, non-ASCII escaping), and most have
    // no trailing newline (#16).  Write the same format, and keep whatever the file
    // had at its end, so an inject that changes nothing is byte-identical.
    std::string new_text = canonical_json::dumps(dest, 2);
    if (!dest_text.empty() && dest_text.back() == '\n') {
        new_text.push_back('\n');
    }

    if (new_text == dest_text) {
        std::cout << "Unchanged: " << fluid_json_path.filename().string() << "\n";
        return;
    }

    // Atomic write: temp file + rename
    auto tmp_path = fluid_json_path;
    tmp_path += ".tmp";
    {
        std::ofstream ofs(tmp_path, std::ios::binary | std::ios::trunc);
        if (!ofs) throw std::runtime_error(fluid + ": could not open " + tmp_path.string() + " for writing");
        ofs.write(new_text.data(), static_cast<std::streamsize>(new_text.size()));
        if (!ofs) throw std::runtime_error(fluid + ": write failed to " + tmp_path.string());
    }
    std::filesystem::rename(tmp_path, fluid_json_path);
    std::cout << "Injected -> " << fluid_json_path.filename().string()
              << " (hash " << (force ? current_hash : expected_hash) << ")\n";
}
