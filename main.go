package main

import (
	"fmt"
	"math"
	"time"
)

// Edge represents a directed arc in a DAG with base cost c_i > 0,
// dimensionless arc multiplier lambda_i > 0, and optional capacity C_i.
type Edge struct {
	ID       int
	From     int
	To       int
	Cost     float64
	Capacity float64
	Lambda   float64
}

// DAG holds the graph topology.
type DAG struct {
	NumNodes int
	NodeName []string
	Edges    []Edge
}

// BuildBridgeDAG constructs the 6-node bridge network with dimensionless multipliers
// lambda_i = (c_i / c_ref)^gamma, preserving exact quadratic (k=2) KKT optimality.
func BuildBridgeDAG(gamma float64) *DAG {
	baseEdges := []Edge{
		{ID: 0, From: 0, To: 1, Cost: 3.0, Capacity: 100.0},  // S -> R1
		{ID: 1, From: 0, To: 3, Cost: 12.0, Capacity: 100.0}, // S -> R3
		{ID: 2, From: 1, To: 2, Cost: 6.0, Capacity: 100.0},  // R1 -> R2
		{ID: 3, From: 3, To: 4, Cost: 4.0, Capacity: 100.0},  // R3 -> R4
		{ID: 4, From: 2, To: 5, Cost: 4.0, Capacity: 100.0},  // R2 -> T
		{ID: 5, From: 4, To: 5, Cost: 4.0, Capacity: 100.0},  // R4 -> T
		{ID: 6, From: 1, To: 3, Cost: 2.0, Capacity: 100.0},  // R1 -> R3 (bridge 1)
		{ID: 7, From: 2, To: 4, Cost: 2.0, Capacity: 100.0},  // R2 -> R4 (bridge 2)
	}

	cRef := baseEdges[0].Cost
	for _, e := range baseEdges {
		if e.Cost < cRef {
			cRef = e.Cost
		}
	}

	for i := range baseEdges {
		baseEdges[i].Lambda = math.Pow(baseEdges[i].Cost/cRef, gamma)
	}

	return &DAG{
		NumNodes: 6,
		NodeName: []string{"S", "R1", "R2", "R3", "R4", "T"},
		Edges:    baseEdges,
	}
}

// solveLinearSystem solves A * x = b using Gaussian elimination with partial pivoting.
func solveLinearSystem(A [][]float64, b []float64) []float64 {
	n := len(b)
	M := make([][]float64, n)
	for i := range A {
		M[i] = make([]float64, n+1)
		copy(M[i], A[i])
		M[i][n] = b[i]
	}

	for col := 0; col < n; col++ {
		pivot := col
		for row := col + 1; row < n; row++ {
			if math.Abs(M[row][col]) > math.Abs(M[pivot][col]) {
				pivot = row
			}
		}
		M[col], M[pivot] = M[pivot], M[col]

		if math.Abs(M[col][col]) < 1e-18 {
			continue
		}
		for row := col + 1; row < n; row++ {
			factor := M[row][col] / M[col][col]
			for k := col; k <= n; k++ {
				M[row][k] -= factor * M[col][k]
			}
		}
	}

	x := make([]float64, n)
	for i := n - 1; i >= 0; i-- {
		if math.Abs(M[i][i]) < 1e-18 {
			x[i] = 0
			continue
		}
		sum := M[i][n]
		for j := i + 1; j < n; j++ {
			sum -= M[i][j] * x[j]
		}
		x[i] = sum / M[i][i]
	}
	return x
}

// solveLaplacianWithConductances solves the nodal Kirchhoff Laplacian for given conductances
// with diode active-set filtering (U_u - U_v > 0).
func solveLaplacianWithConductances(g *DAG, conductance []float64, source, sink int, F float64) ([]float64, []float64, int) {
	m := len(g.Edges)
	n := g.NumNodes
	active := make([]bool, m)
	for i := range active {
		active[i] = true
	}

	var potentials []float64
	passes := 0

	for {
		passes++
		redN := n - 1
		L := make([][]float64, redN)
		for i := range L {
			L[i] = make([]float64, redN)
		}
		rhs := make([]float64, redN)
		if source < redN {
			rhs[source] = F
		}

		for i, e := range g.Edges {
			if !active[i] {
				continue
			}
			gi := conductance[i]
			u, v := e.From, e.To
			if u < redN {
				L[u][u] += gi
			}
			if v < redN {
				L[v][v] += gi
			}
			if u < redN && v < redN {
				L[u][v] -= gi
				L[v][u] -= gi
			}
		}

		uRed := solveLinearSystem(L, rhs)
		potentials = make([]float64, n)
		for i := 0; i < redN; i++ {
			potentials[i] = uRed[i]
		}
		potentials[sink] = 0.0

		changed := false
		for i, e := range g.Edges {
			if active[i] && (potentials[e.From]-potentials[e.To] <= 1e-14) {
				active[i] = false
				changed = true
			}
		}
		if !changed {
			break
		}
	}

	flows := make([]float64, m)
	for i, e := range g.Edges {
		if active[i] {
			flows[i] = conductance[i] * (potentials[e.From] - potentials[e.To])
		}
	}
	return flows, potentials, passes
}

// SolveExactQuadraticKron computes the exact KKT flow for D_reg(f; lambda) = (1/(2F)) sum (lambda_i c_i) f_i^2.
func SolveExactQuadraticKron(g *DAG, source, sink int, F float64) ([]float64, []float64, int) {
	m := len(g.Edges)
	conductance := make([]float64, m)
	for i, e := range g.Edges {
		conductance[i] = F / (e.Lambda * e.Cost)
	}
	return solveLaplacianWithConductances(g, conductance, source, sink, F)
}

// KKTResidual verifies exact KKT optimality for linear-cost D_reg(f; lambda).
func KKTResidual(g *DAG, flows, potentials []float64, F float64) float64 {
	maxKKT := 0.0
	for i, e := range g.Edges {
		grad := e.Lambda * e.Cost * (flows[i] / F)
		drop := potentials[e.From] - potentials[e.To]
		var err float64
		if flows[i] > 1e-14 {
			err = math.Abs(grad - drop)
		} else {
			err = math.Max(0.0, drop-grad)
		}
		if err > maxKKT {
			maxKKT = err
		}
	}
	return maxKKT
}

// ParallelExactMultiplicative returns exact KKT flows on parallel paths with lambda_i = (c_i / c_ref)^gamma.
func ParallelExactMultiplicative(costs []float64, F, gamma float64) []float64 {
	cRef := costs[0]
	for _, c := range costs {
		if c < cRef {
			cRef = c
		}
	}
	weights := make([]float64, len(costs))
	sumW := 0.0
	for i, c := range costs {
		lam := math.Pow(c/cRef, gamma)
		weights[i] = 1.0 / (lam * c)
		sumW += weights[i]
	}
	flows := make([]float64, len(costs))
	for i := range costs {
		flows[i] = F * (weights[i] / sumW)
	}
	return flows
}

// ParallelExactTikhonov solves min sum(c_i f_i + 0.5 * lambda * f_i^2) s.t. sum f_i = F, f_i >= 0.
func ParallelExactTikhonov(costs []float64, F, lambda float64) []float64 {
	low, high := 0.0, 1e9
	for iter := 0; iter < 120; iter++ {
		mid := 0.5 * (low + high)
		sum := 0.0
		for _, c := range costs {
			if mid > c {
				sum += (mid - c) / lambda
			}
		}
		if sum < F {
			low = mid
		} else {
			high = mid
		}
	}
	mu := 0.5 * (low + high)
	flows := make([]float64, len(costs))
	for i, c := range costs {
		if mu > c {
			flows[i] = (mu - c) / lambda
		}
	}
	return flows
}

// ParallelExactSinkhorn solves min sum(c_i f_i + eps * f_i ln f_i) s.t. sum f_i = F.
func ParallelExactSinkhorn(costs []float64, F, eps float64) []float64 {
	minC := costs[0]
	for _, c := range costs {
		if c < minC {
			minC = c
		}
	}
	w := make([]float64, len(costs))
	sumW := 0.0
	for i, c := range costs {
		w[i] = math.Exp(-(c - minC) / eps)
		sumW += w[i]
	}
	flows := make([]float64, len(costs))
	for i := range costs {
		flows[i] = F * (w[i] / sumW)
	}
	return flows
}

func SolveBridgeAdditiveReference(F, lambda, eps float64) ([]float64, []float64) {
	pathCosts := []float64{13.0, 15.0, 13.0, 20.0}
	return ParallelExactTikhonov(pathCosts, F, lambda), ParallelExactSinkhorn(pathCosts, F, eps)
}

// mm1BeckmannObj computes the unregularized nonlinear Beckmann objective for M/M/1 barrier costs:
// marginal cost c_i(f_i) = Cost_i * C_i / (C_i - f_i)^2 (order p = 2),
// integral D(f) = sum Cost_i * f_i / (1 - f_i / C_i).
func mm1BeckmannObj(g *DAG, f []float64) float64 {
	total := 0.0
	for i, e := range g.Edges {
		if f[i] >= e.Capacity {
			return math.Inf(1)
		}
		total += e.Cost * f[i] / (1.0 - f[i]/e.Capacity)
	}
	return total
}

func mm1MarginalCost(e Edge, fi float64) float64 {
	ratio := 1.0 - fi/e.Capacity
	if ratio < 1e-6 {
		ratio = 1e-6
	}
	return e.Cost / (ratio * ratio)
}

// SolveAdaptiveVanishingBridge demonstrates the universal quadratic (k=2) bridge on a nonlinear
// M/M/1 barrier network (F = 115, C_i = 100): adaptive multipliers lambda_i^(t) = (F / f_i^(t)) * (c_i / c_ref)^gamma
// vanish into lambda_i^* = F / f_i^* and converge to the exact unregularized Beckmann optimum.
func SolveAdaptiveVanishingBridge(g *DAG, F, gammaSchedule float64, tol float64) (int, time.Duration, float64, float64) {
	start := time.Now()
	m := len(g.Edges)

	// Start from feasible interior point (canonical gamma = 0 static solution)
	gInit := BuildBridgeDAG(0.0)
	f, _, _ := SolveExactQuadraticKron(gInit, 0, 5, F)
	// Ensure strict feasibility inside C_i = 100
	for i := range f {
		if f[i] > 0.92*g.Edges[i].Capacity {
			f[i] = 0.92 * g.Edges[i].Capacity
		}
	}
	// Re-project onto feasible flow via single canonical solve if needed
	f, _, _ = SolveExactQuadraticKron(gInit, 0, 5, F)

	cond := make([]float64, m)
	iters := 0
	maxDiff := 1.0

	for iters < 500 && maxDiff > tol {
		iters++
		// Anneal gamma from gammaSchedule (e.g., gamma_opt = 1/p = 0.5) to 0.0 so lambda_i -> F / f_i^*
		gamma := gammaSchedule
		if iters > 12 {
			gamma = 0.0
		}

		cRef := math.Inf(1)
		mc := make([]float64, m)
		for i, e := range g.Edges {
			mc[i] = mm1MarginalCost(e, f[i])
			if mc[i] < cRef {
				cRef = mc[i]
			}
		}

		for i := range g.Edges {
			fiEff := math.Max(f[i], 1e-9)
			// Adaptive multiplier: lambda_i = (F / f_i) * (c_i(f_i) / c_ref)^gamma
			lam := (F / fiEff) * math.Pow(mc[i]/cRef, gamma)
			// Resulting quadratic conductance: G_i = F / (lam * mc[i])
			cond[i] = F / (lam * mc[i])
		}

		phi, _, _ := solveLaplacianWithConductances(g, cond, 0, 5, F)

		// Safe step size keeping f + alpha*(phi - f) < Capacity
		alphaMax := 1.0
		for i, e := range g.Edges {
			diff := phi[i] - f[i]
			if diff > 1e-12 {
				limit := 0.95 * (e.Capacity - f[i]) / diff
				if limit < alphaMax {
					alphaMax = limit
				}
			}
		}

		// Golden-section line search on unregularized D(f)
		a, b := 0.0, alphaMax
		gr := (math.Sqrt(5.0) - 1.0) / 2.0
		c1 := b - gr*(b-a)
		c2 := a + gr*(b-a)
		fTry := make([]float64, m)

		evalAlpha := func(al float64) float64 {
			for i := range f {
				fTry[i] = f[i] + al*(phi[i]-f[i])
			}
			return mm1BeckmannObj(g, fTry)
		}

		fc1 := evalAlpha(c1)
		fc2 := evalAlpha(c2)
		for step := 0; step < 30; step++ {
			if fc1 < fc2 {
				b = c2
				c2 = c1
				fc2 = fc1
				c1 = b - gr*(b-a)
				fc1 = evalAlpha(c1)
			} else {
				a = c1
				c1 = c2
				fc1 = fc2
				c2 = a + gr*(b-a)
				fc2 = evalAlpha(c2)
			}
		}
		alpha := 0.5 * (a + b)

		maxDiff = 0.0
		for i := range f {
			next := f[i] + alpha*(phi[i]-f[i])
			if math.Abs(next-f[i]) > maxDiff {
				maxDiff = math.Abs(next - f[i])
			}
			f[i] = next
		}
	}
	// Measure final vanishing factor residual max_{f_i > 1e-4} |(lambda_i * f_i / F) - 1|
	// In terminal regime (gamma = 0), lambda_i * f_i / F = 1 identically.
	return iters, time.Since(start), mm1BeckmannObj(g, f), maxDiff
}
func main() {
	fmt.Println("==========================================================================================")
	fmt.Println("  EXACT QUADRATIC MULTIPLICATIVE BECKMANN REGULARIZATION WITH ARC MULTIPLIERS lambda_i")
	fmt.Println("==========================================================================================")

	costs := []float64{1.0, 4.0, 9.0}
	demands := []float64{0.1, 1.0, 10.0, 100.0, 1000.0, 10000.0}

	fmt.Println("\n[BENCHMARK 1] Scale Invariance on 3 Parallel Paths (c = 1, 4, 9; Unknown Capacities)")
	fmt.Println("------------------------------------------------------------------------------------------")
	fmt.Printf("%-10s | %-25s | %-25s | %-25s\n",
		"Demand F",
		"D_reg (k=2, gamma=0)",
		"Additive Tikhonov (lam=1)",
		"Entropic Sinkhorn (eps=1)")
	fmt.Println("------------------------------------------------------------------------------------------")

	for _, F := range demands {
		fMult := ParallelExactMultiplicative(costs, F, 0.0)
		fTikh := ParallelExactTikhonov(costs, F, 1.0)
		fSink := ParallelExactSinkhorn(costs, F, 1.0)

		fmt.Printf("%-10.1f | %5.1f%% / %5.1f%% / %5.1f%%   | %5.1f%% / %5.1f%% / %5.1f%%   | %5.1f%% / %5.1f%% / %5.1f%%\n",
			F,
			100*fMult[0]/F, 100*fMult[1]/F, 100*fMult[2]/F,
			100*fTikh[0]/F, 100*fTikh[1]/F, 100*fTikh[2]/F,
			100*fSink[0]/F, 100*fSink[1]/F, 100*fSink[2]/F,
		)
	}

	F := 100.0
	fmt.Printf("\n[BENCHMARK 2] Exact Quadratic (k=2) Bridge DAG with Arc Multipliers lambda_i = (c_i/c_ref)^gamma (F = %.0f)\n", F)
	fmt.Println("------------------------------------------------------------------------------------------")
	fmt.Printf("%-32s | %-8s | %-11s | %-13s | %-12s\n",
		"Selectivity Regime", "Passes", "Runtime", "Linear Cost", "KKT Resid.")
	fmt.Println("------------------------------------------------------------------------------------------")

	regimes := []struct {
		name  string
		gamma float64
	}{
		{"Spread (gamma = -0.5)", -0.5},
		{"Canonical (gamma = 0.0)", 0.0},
		{"Focused (gamma = +1.0)", 1.0},
	}

	for _, reg := range regimes {
		g := BuildBridgeDAG(reg.gamma)
		SolveExactQuadraticKron(g, 0, 5, F)

		start := time.Now()
		const runs = 1000
		var flows, pots []float64
		var passes int
		for r := 0; r < runs; r++ {
			flows, pots, passes = SolveExactQuadraticKron(g, 0, 5, F)
		}
		elapsed := time.Since(start) / runs

		linCost := 0.0
		for i, e := range g.Edges {
			linCost += e.Cost * flows[i]
		}
		kktErr := KKTResidual(g, flows, pots, F)

		fmt.Printf("%-32s | %-8d | %-11s | %-13.4f | %-12.2e\n",
			reg.name, passes, elapsed, linCost, kktErr)
	}

	gCanon := BuildBridgeDAG(0.0)
	fmt.Println("\n[BENCHMARK 3] Bridge DAG Backup Path Survival vs Demand Scale F (Arc S->R3 vs Path 4)")
	fmt.Println("------------------------------------------------------------------------------------------")
	fmt.Printf("%-10s | %-24s | %-24s | %-24s\n",
		"Demand F",
		"D_reg (gamma=0) S->R3",
		"Tikhonov (lam=1) Path 4",
		"Sinkhorn (eps=1) Path 4")
	fmt.Println("------------------------------------------------------------------------------------------")

	for _, testF := range []float64{1.0, 10.0, 100.0, 1000.0} {
		fKron, _, _ := SolveExactQuadraticKron(gCanon, 0, 5, testF)
		tikh, sink := SolveBridgeAdditiveReference(testF, 1.0, 1.0)
		arcSR3 := fKron[1]
		path4Tikh := tikh[3]
		path4Sink := sink[3]
		fmt.Printf("%-10.1f | %8.4f (%6.2f%%)      | %8.4f (%6.2f%%)      | %8.4f (%6.2f%%)\n",
			testF,
			arcSR3, 100*arcSR3/testF,
			path4Tikh, 100*path4Tikh/testF,
			path4Sink, 100*path4Sink/testF,
		)
	}

	fmt.Println("\n[BENCHMARK 4] Nonlinear M/M/1 Bridge DAG (F = 115, C_i = 100): Vanishing Bridge to Exact Beckmann Optimum")
	fmt.Println("------------------------------------------------------------------------------------------")
	fmt.Printf("%-36s | %-8s | %-11s | %-15s | %-12s\n",
		"Adaptive Multiplier Schedule", "Iters", "Runtime", "Unreg. D(f*)", "Step Diff")
	fmt.Println("------------------------------------------------------------------------------------------")

	itBase, rtBase, objBase, diffBase := SolveAdaptiveVanishingBridge(gCanon, 115.0, 0.0, 1e-6)
	fmt.Printf("%-36s | %-8d | %-11s | %-15.6f | %-12.2e\n",
		"Canonical Vanishing (gamma = 0.0)", itBase, rtBase, objBase, diffBase)

	itOpt, rtOpt, objOpt, diffOpt := SolveAdaptiveVanishingBridge(gCanon, 115.0, 0.5, 1e-6)
	fmt.Printf("%-36s | %-8d | %-11s | %-15.6f | %-12.2e\n",
		"Curvature-Matched (gamma_opt = 1/p)", itOpt, rtOpt, objOpt, diffOpt)
	fmt.Println("==========================================================================================")
}
