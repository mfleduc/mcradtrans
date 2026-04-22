// ThreeDSimulate.cpp
// Rcpp implementation of the 3D Monte Carlo radiative transfer simulation
// Translated from MATLAB ThreeDSimulate.m (full version from ATOC 5235 project)
//
// Simulates photon transport through a horizontally infinite 3D layer,
// computing reflection, transmission, and absorption coefficients,
// per-photon path lengths and displacements for path length distribution
// analysis, and a two-row irradiance bin counter (downward, upward) as
// a function of optical depth.
//
// Scattering angles are drawn from the Henyey-Greenstein distribution
// via the analytic inverse CDF:
//   cos(theta) = (1/(2g)) * (1 + g^2 - ((1-g^2)/(1-g+2g*u))^2)
// for u ~ Uniform(0,1).
//
// Solar zenith angle (SZA) is supported: the initial downward step is
// scaled by cos(SZA) so that the vertical component of the first step
// is step * cos(SZA).
//
// Usage from R:
//   library(Rcpp)
//   sourceCpp("ThreeDSimulate.cpp")
//   result <- ThreeDSimulate(list(
//     Nphotons     = 10000L,
//     opticalDepth = 2.0,
//     mfp          = 1.0,
//     ssa          = 0.9,
//     asymmetry    = 0.85,
//     sza          = 0.0,
//     nBins        = 100L,
//     scatteringProbs = "Henyey-Greenstein"
//   ))

// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// ------------------------------------------------------------
// Sample cos(theta) from Henyey-Greenstein distribution
// via analytic inverse CDF.
// For g == 0 returns uniform on [-1, 1] (isotropic scattering).
// ------------------------------------------------------------
inline double hg_sample_cos(double g, double u) {
  if (std::abs(g) < 1e-10) {
    return 2.0 * u - 1.0;
  }
  double s  = 2.0 * u - 1.0;
  double mu = (1.0 / (2.0 * g)) *
    (1.0 + g * g -
    std::pow((1.0 - g * g) / (1.0 + g * s), 2.0));
  return std::max(-1.0, std::min(1.0, mu));
}

// ------------------------------------------------------------
// Sample step size from Exp(mfp) via inverse CDF
// ------------------------------------------------------------
inline double exp_sample(double mfp, double u) {
  if (u < 1e-300) u = 1e-300;
  return -mfp * std::log(u);
}

// ------------------------------------------------------------
// Update irradiance bin counter for a step from tauZ_old to tauZ_new
// row 0 = downward (tauZ increasing), row 1 = upward (tauZ decreasing)
// Only bins within [0, optDepth] are counted
// ------------------------------------------------------------
inline void update_bins(NumericMatrix& binCounter,
                        const NumericVector& binEdges,
                        int nBins,
                        double tauZ_old,
                        double tauZ_new,
                        double optDepth) {
  double tauMin = std::min(tauZ_old, tauZ_new);
  double tauMax = std::max(tauZ_old, tauZ_new);
  // Clamp to layer boundaries for bin counting
  tauMin = std::max(tauMin, 0.0);
  tauMax = std::min(tauMax, optDepth);
  if (tauMin >= tauMax) return;

  int row = (tauZ_new >= tauZ_old) ? 0 : 1;

  for (int b = 0; b < nBins; b++) {
    if (binEdges[b] < tauMax && binEdges[b + 1] > tauMin) {
      binCounter(row, b) += 1.0;
    }
  }
}

//' 3D Monte Carlo Radiative Transfer Simulation
//'
//' Simulates photon transport through a horizontally infinite 3D layer
//' using the Henyey-Greenstein phase function. Returns reflection,
//' transmission, and absorption coefficients, per-photon path length
//' data for distribution analysis, and an irradiance profile.
//'
//'@param input A named list with fields:
//'   \describe{
//'     \item{Nphotons}{Number of photons (integer)}
//'     \item{opticalDepth}{Total optical depth of the layer (double)}
//'     \item{mfp}{Mean free path (double, default 1.0)}
//'     \item{ssa}{Single scattering albedo in [0,1] (double)}
//'     \item{asymmetry}{HG asymmetry parameter g in (-1,1) (double)}
//'     \item{sza}{Solar zenith angle in radians (double, default 0.0).
//'       SZA=0 means photons enter vertically.}
//'     \item{nBins}{Number of optical depth bins for irradiance profile
//'       (integer, default 100)}
//'     \item{scatteringProbs}{String "Henyey-Greenstein". Custom phase
//'       functions are not yet implemented and will fall back to HG
//'       with a warning.}
//'   }
//'@return A named list with fields:
//'   \describe{
//'     \item{RTA}{Numeric vector c(R, T, A)}
//'     \item{FDwnUp}{2 x nBins matrix: row 1 = downward irradiance,
//'       row 2 = upward irradiance, normalized by Nphotons}
//'     \item{bins}{Optical depth bin centers for FDwnUp}
//'     \item{distances}{Per-photon total path lengths (zero for
//'       photons that exceeded maxSteps)}
//'     \item{displacements}{Per-photon final vertical tau_z position.
//'       Negative = reflected, >= opticalDepth = transmitted.}
//'     \item{nSteps}{Per-photon step counts}
//'     \item{nPhotonsRemoved}{Photons that exceeded maxSteps}
//'     \item{errCode}{0 on success}
//'   }
//'@export
// [[Rcpp::export]]
 List ThreeDSimulate(List input) {

   // --- Parse inputs ---
   int    Nphotons = as<int>(input["Nphotons"]);
   double optDepth = as<double>(input["opticalDepth"]);
   double mfp      = input.containsElementNamed("mfp") ?
   as<double>(input["mfp"]) : 1.0;
   double ssa      = as<double>(input["ssa"]);
   double g        = as<double>(input["asymmetry"]);
   double sza      = input.containsElementNamed("sza") ?
   as<double>(input["sza"]) : 0.0;
   int    nBins    = input.containsElementNamed("nBins") ?
   as<int>(input["nBins"]) : 100;

   // Warn if non-HG phase function requested
   if (input.containsElementNamed("scatteringProbs")) {
     SEXP sp = input["scatteringProbs"];
     if (TYPEOF(sp) == STRSXP) {
       std::string stype = as<std::string>(sp);
       if (stype != "Henyey-Greenstein") {
         Rcpp::warning("Custom scattering PDF not implemented; "
                         "falling back to Henyey-Greenstein.");
       }
     } else {
       Rcpp::warning("Custom scattering PDF not implemented; "
                       "falling back to Henyey-Greenstein.");
     }
   }

   double cosSZA = std::cos(sza);

   // Maximum steps per photon — matches the full MATLAB version
   // which uses 1e3 * optDepth / mfp
   int maxSteps = std::max(10, (int)std::ceil(1e3 * optDepth / mfp));

   // Irradiance bin setup
   NumericVector bins(nBins);
   NumericVector binEdges(nBins + 1);
   for (int i = 0; i <= nBins; i++)
     binEdges[i] = optDepth * (double)i / nBins;
   for (int i = 0; i < nBins; i++)
     bins[i] = (binEdges[i] + binEdges[i + 1]) / 2.0;

   NumericMatrix binCounter(2, nBins);
   std::fill(binCounter.begin(), binCounter.end(), 0.0);

   // Per-photon output arrays
   NumericVector travelDists(Nphotons, 0.0);
   NumericVector travelDisps(Nphotons, 0.0);
   IntegerVector nStepsVec(Nphotons,   0);

   // Counters
   int R_count  = 0;
   int T_count  = 0;
   int A_count  = 0;
   int nRemoved = 0;

   // Pre-allocate per-photon random number vectors
   NumericVector u_steps(maxSteps + 2);
   NumericVector u_theta(maxSteps + 2);
   NumericVector u_phi(maxSteps + 2);
   NumericVector u_abs(maxSteps + 2);

   // ------------------------------------------------------------
   // Photon loop
   // ------------------------------------------------------------
   for (int ph = 0; ph < Nphotons; ph++) {

     // Draw all random numbers upfront for this photon
     u_steps = runif(maxSteps + 2);
     u_theta = runif(maxSteps + 2);
     u_phi   = runif(maxSteps + 2);
     u_abs   = runif(maxSteps + 2);

     // --- Initial step ---
     // Photon enters from the top at solar zenith angle SZA.
     // Vertical component of first step = step * cos(SZA).
     double step0     = exp_sample(mfp, u_steps[0]);
     double tauZ      = step0 * cosSZA;
     double totalDist = step0;

     // Record initial downward step in irradiance counter
     update_bins(binCounter, binEdges, nBins, 0.0, tauZ, optDepth);

     // Basis vectors: 3x3 row-major, initialized to identity
     double B[3][3] = {
       {1.0, 0.0, 0.0},
       {0.0, 1.0, 0.0},
       {0.0, 0.0, 1.0}
     };

     bool absFlag = false;
     int  cnt     = 0;

     // ------------------------------------------------------------
     // Step loop
     // ------------------------------------------------------------
     while (!absFlag && tauZ > 0.0 && tauZ < optDepth && cnt < maxSteps) {

       cnt++;

       if (u_abs[cnt] <= ssa) {
         // --- Scattering event ---

         // Sample scattering angle from HG distribution
         double cosT = hg_sample_cos(g, u_theta[cnt]);
         double sinT = std::sqrt(std::max(0.0, 1.0 - cosT * cosT));
         double phi  = 2.0 * M_PI * u_phi[cnt];
         double cosP = std::cos(phi);
         double sinP = std::sin(phi);

         // New direction in local (photon) frame
         double dir_local[3] = { sinT * cosP, sinT * sinP, cosT };

         // Transform to global frame: Omega = B * dir_local
         double Omega[3] = {0.0, 0.0, 0.0};
         for (int i = 0; i < 3; i++)
           for (int j = 0; j < 3; j++)
             Omega[i] += B[i][j] * dir_local[j];

         // Sample next step size and update position
         double step  = exp_sample(mfp, u_steps[cnt + 1]);
         totalDist   += step;

         double tauZ_old = tauZ;
         tauZ           += Omega[2] * step;

         // Update irradiance bin counter
         update_bins(binCounter, binEdges, nBins,
                     tauZ_old, tauZ, optDepth);

         // Update basis vectors: B_new = B * M
         // M is the rotation matrix for this scattering event
         // (Bohren & Clothiaux Eq. 6.76):
         //   M = [[ct*cp, -sp, st*cp],
         //        [ct*sp,  cp, st*sp],
         //        [-st,     0,    ct]]
         double M[3][3] = {
           { cosT*cosP, -sinP,  sinT*cosP },
           { cosT*sinP,  cosP,  sinT*sinP },
           { -sinT,      0.0,   cosT      }
         };

         double B_new[3][3];
         for (int i = 0; i < 3; i++)
           for (int j = 0; j < 3; j++) {
             B_new[i][j] = 0.0;
             for (int k = 0; k < 3; k++)
               B_new[i][j] += B[i][k] * M[k][j];
           }
           for (int i = 0; i < 3; i++)
             for (int j = 0; j < 3; j++)
               B[i][j] = B_new[i][j];

       } else {
         // --- Absorption event ---
         absFlag = true;
       }
     } // end step loop

     // --- Record per-photon outputs ---
     travelDists[ph] = totalDist;
     travelDisps[ph] = tauZ;
     nStepsVec[ph]   = cnt + 1;  // +1 accounts for initial step

     // --- Tally photon fate ---
     if (absFlag) {
       A_count++;
     } else if (tauZ < 0.0) {
       R_count++;
     } else if (tauZ >= optDepth) {
       T_count++;
     } else {
       // Exceeded maxSteps without leaving the layer
       nRemoved++;
       travelDists[ph] = 0.0;
       travelDisps[ph] = 0.0;
       nStepsVec[ph]   = 0;
     }

   } // end photon loop

   // --- Normalize ---
   int    nEffective = Nphotons - nRemoved;
   double R_out = 0.0, T_out = 0.0, A_out = 0.0;
   if (nEffective > 0) {
     R_out = (double)R_count / nEffective;
     T_out = (double)T_count / nEffective;
     A_out = (double)A_count / nEffective;
   } else {
     Rcpp::warning("All photons removed due to maxSteps limit. "
                     "Consider reducing opticalDepth or increasing mfp or maxSteps.");
   }

   // Normalize irradiance profile by total photon count
   NumericMatrix FDwnUp(2, nBins);
   for (int i = 0; i < 2; i++)
     for (int b = 0; b < nBins; b++)
       FDwnUp(i, b) = binCounter(i, b) / Nphotons;

   rownames(FDwnUp) = CharacterVector::create("down", "up");

   return List::create(
     Named("RTA")             = NumericVector::create(R_out, T_out, A_out),
     Named("FDwnUp")          = FDwnUp,
     Named("bins")            = bins,
     Named("distances")       = travelDists,
     Named("displacements")   = travelDisps,
     Named("nSteps")          = nStepsVec,
     Named("nPhotonsRemoved") = nRemoved,
     Named("errCode")         = 0
   );
 }
