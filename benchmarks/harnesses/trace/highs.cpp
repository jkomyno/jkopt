// Same protocol as main.rs. Only warm QP updates retain a session.
#include <Highs.h>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>

using namespace std::chrono;
int main(int argc, char **argv) {
    if (argc != 7 && argc != 8) return 2;
    const std::string kind(argv[1]);
    const double limit = std::stod(argv[3]), tol = std::stod(argv[4]);
    const double repeat = std::stod(argv[5]);
    Highs parsed;
    parsed.setOptionValue("output_flag", false);
    if (parsed.readModel(argv[2]) == HighsStatus::kError) return 3;
    const auto &model = parsed.getModel();
    const auto &lp = model.lp_;
    const bool mip = kind == "milp";
    if (!mip && lp.isMip()) return 4;
    const bool warm = argc == 8;
    const bool ipm = kind == "lp-ipm";
    nanoseconds epoch{};
    steady_clock::time_point start;
    for (;;) {
        Highs h;
        auto option = [&](const char *name, auto value) {
            if (h.setOptionValue(name, value) != HighsStatus::kOk)
                throw std::runtime_error(name);
        };
        option("output_flag", false);
        option("threads", 1);
        for (auto k : {"primal_feasibility_tolerance", "dual_feasibility_tolerance",
                       "optimality_tolerance", "ipm_optimality_tolerance",
                       "mip_rel_gap", "mip_abs_gap", "mip_feasibility_tolerance"})
            option(k, tol);
        if (kind == "qp") option("qp_regularization_value", 1e-12);
        if (ipm) option("solver", "ipm");
        if (warm) {
            if (kind != "qp" || h.readModel(argv[7]) == HighsStatus::kError) return 7;
            auto updated = h.getModel();
            updated.lp_.model_name_ = lp.model_name_;
            updated.lp_.col_cost_ = lp.col_cost_;
            updated.lp_.row_lower_ = lp.row_lower_;
            updated.lp_.row_upper_ = lp.row_upper_;
            if (!updated.equalButForNames(model)) return 11;
            option("time_limit", limit);
            h.run();
            if (h.getModelStatus() != HighsModelStatus::kOptimal) return 8;
        }
        const auto initial = warm ? h.getLp() : HighsLp{};
        if (warm && (lp.num_col_ != initial.num_col_ || lp.num_row_ != initial.num_row_))
            return 9;
        if (!epoch.count()) {
            epoch = duration_cast<nanoseconds>(system_clock::now().time_since_epoch());
            start = steady_clock::now();
        }
        bool forward = true;
        nanoseconds elapsed{};
        do {
            if (warm) {
                const auto &next = forward ? lp : initial;
                if (h.changeColsCost(0, next.num_col_ - 1, next.col_cost_.data()) == HighsStatus::kError ||
                    h.changeRowsBounds(0, next.num_row_ - 1, next.row_lower_.data(),
                                       next.row_upper_.data()) == HighsStatus::kError) return 10;
                forward = !forward;
            } else if (h.passModel(model) == HighsStatus::kError) return 5;
            option("time_limit", warm ? limit + h.getRunTime() : limit);
            h.run();
            elapsed = duration_cast<nanoseconds>(steady_clock::now() - start);
        } while (warm && elapsed < duration<double>(repeat));
        if (elapsed < duration<double>(repeat)) continue;
        const auto &info = h.getInfo();
        const auto &sol = h.getSolution();
        auto status = h.modelStatusToString(h.getModelStatus());
        if (h.getModelStatus() == HighsModelStatus::kTimeLimit) status = "TimeLimit";
        const bool point = sol.value_valid &&
            (!mip || info.primal_solution_status == kSolutionStatusFeasible);
        std::cout << std::setprecision(17) << epoch.count() << '\t' << elapsed.count()
                  << '\t' << status << '\t' << std::max<HighsInt>(0, info.simplex_iteration_count) +
                        std::max<HighsInt>(0, info.ipm_iteration_count) +
                        std::max<HighsInt>(0, info.qp_iteration_count)
                  << '\t' << (mip ? info.mip_node_count : 0)
                  << '\t' << (point ? info.objective_function_value : NAN)
                  << '\t' << (mip ? info.mip_dual_bound : NAN) << '\t' << (warm ? "update" : ipm ? "ipm" : "choose") << '\n';
        if (!repeat && point && (mip || sol.dual_valid)) {
            std::ofstream out(argv[6]);
            out << std::setprecision(17);
            if (!mip) out << elapsed.count() * 1e-9 << '\n';
            for (HighsInt j = 0; j < lp.num_col_; j++)
                out << lp.col_names_.at(j) << '\t' << sol.col_value.at(j) << '\n';
            if (!mip)
                for (HighsInt i = 0; i < lp.num_row_; i++)
                    out << lp.row_names_.at(i) << '\t' << sol.row_dual.at(i) << '\n';
            if (!out) return 6;
        }
        return 0;
    }
}
