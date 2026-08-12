#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "DataStructures/MaxFlow/MaxFlowInstance.h"
#include "Helpers/Timer.h"
#include "Algorithms/StaticMinCut/IBFS.h"
#include "Algorithms/ParametricMinCut/DichotomicScheme.h"
#include "Algorithms/ParametricMinCut/ParametricIBFS.h"

using LinearFunction = LinearFlowFunction;
using Instance = ParametricMaxFlowInstance<LinearFunction>;
using Wrapper = DichotomicSchemeMaxFlowWrapper<LinearFunction>;
using StaticSearch = IBFS<Wrapper>;
using DS = DichotomicScheme<LinearFunction, StaticSearch, false>;

static std::string value(int argc, char** argv, const std::string& key) {
    for (int i = 1; i + 1 < argc; ++i) {
        if (argv[i] == key) return argv[i + 1];
    }
    return "";
}

int main(int argc, char** argv) {
    const std::string input = value(argc, argv, "-i");
    const std::string summary_path = value(argc, argv, "-o");
    const std::string solution_path = value(argc, argv, "-s");
    const std::string repetitions_text = value(argc, argv, "-r");
    const std::string alpha_max_text = value(argc, argv, "-max");
    if (input.empty() || summary_path.empty() || solution_path.empty()) {
        std::cerr << "usage: PBFSRunner -i instance.pmax -o summary.csv -s solution.csv "
                     "[-r repetitions] [-max alpha_max]\n";
        return EXIT_FAILURE;
    }
    const int repetitions = repetitions_text.empty() ? 5 : std::stoi(repetitions_text);
    const double alpha_max = alpha_max_text.empty() ? 10.0 : std::stod(alpha_max_text);

    Instance instance;
    instance.fromDimacs<false>(input, INFTY);
    instance.alphaMin = 0.0;
    instance.alphaMax = alpha_max;

    std::ofstream summary(summary_path);
    summary << "algorithm,repetition,runtime_us,breakpoints\n";
    std::vector<double> pbfs_vertices;
    std::vector<double> ds_vertices;

    for (int repetition = -1; repetition < repetitions; ++repetition) {
        Timer pbfs_timer;
        ParametricIBFS<LinearFunction, false> pbfs(instance);
        pbfs.run();
        const double pbfs_runtime = pbfs_timer.elapsedMicroseconds();

        Timer ds_timer;
        DS ds(instance, 0.0);
        ds.run();
        const double ds_runtime = ds_timer.elapsedMicroseconds();

        if (repetition == -1) {
            pbfs_vertices = pbfs.getVertexBreakpoints();
            ds_vertices = ds.getVertexBreakpoints();
            continue;
        }
        summary << "PBFS," << repetition << ',' << std::setprecision(17)
                << pbfs_runtime << ',' << pbfs.getBreakpoints().size() << '\n';
        summary << "DS[IBFS]," << repetition << ',' << std::setprecision(17)
                << ds_runtime << ',' << ds.getBreakpoints().size() << '\n';
    }

    std::ofstream solution(solution_path);
    solution << "vertex,pbfs_breakpoint,ds_breakpoint\n";
    for (std::size_t vertex = 0; vertex < pbfs_vertices.size(); ++vertex) {
        solution << vertex << ',' << std::setprecision(17)
                 << pbfs_vertices[vertex] << ',' << ds_vertices[vertex] << '\n';
    }
    return EXIT_SUCCESS;
}
