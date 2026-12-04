
#define TOL_P 1e-1
#define TOL_M 1e-4
#define TOL_F 1e-1
#define TOL_EM 1e-8 // relative to |J| (absolute when |J| < 1)
#define EM_ITER_MAX 1000
// inner iterations of the M step of the dependent multiplex models with missing values
// (no closed form): stop when the gain is below TOL_INNER_EM relative to |PL|
#define TOL_INNER_EM 1e-10
#define INNER_EM_ITER_MAX 1000
#define USE_SQUAREM 1 // acceleration of the EM
#define SPARSE_DENSITY 0.15 // adjacency stored sparse below this density of non-zero entries
#define TOL_NODE_COV 1e-4
#define TOL_NODE_COV_REL 1e-10

#define MIN_VAL 1e-6

#define BFGS_ITER_MIN 2
#define BFGS_ITER_MAX 500
#define LINE_SEARCH_ITER_MAX 40

//#define DEBUG_EM
//#define DEBUG_E
//#define DEBUG_M
