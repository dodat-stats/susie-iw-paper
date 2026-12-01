// Whole-locus entry point for pinned upstream DENTIST; no statistical reimplementation.
#include "invoker.h"
#include <iomanip>
#include <limits>
#include <memory>
#include <stdexcept>

static vector<double> read_doubles(const string& path, size_t count);

int main(int argc, char** argv) {
    try {
        if (argc != 9)
            throw runtime_error("Usage: dentist-locus J N_ref R.bin z.bin output.tsv iterations svd_prop threads");
        const int J = stoi(argv[1]);
        const int N_ref = stoi(argv[2]);
        Options opt; // Pinned defaults, with explicit paper GWAS grouping override.
        opt.groupingPvalue_thresh = 0.01;
        opt.nIterations = stoi(argv[6]);
        opt.propPCtrunc = stod(argv[7]);
        int threads = stoi(argv[8]);
        if (J < 20 || N_ref < 20 || opt.nIterations < 1 || threads < 1 ||
            !isfinite(opt.propPCtrunc) || opt.propPCtrunc <= 0 || opt.propPCtrunc > 1)
            throw runtime_error("Invalid dimensions or computational settings");
        auto R = read_doubles(argv[3], size_t(J) * J);
        auto z = read_doubles(argv[4], J);
        for (int i = 0; i < J; ++i) {
            if (abs(R[size_t(i)*J+i] - 1) > 1e-10)
                throw runtime_error("LD diagonal must equal one");
            for (int j = 0; j < J; ++j)
                if (abs(R[size_t(i)*J+j]) > 1 + 1e-10 ||
                    abs(R[size_t(i)*J+j] - R[size_t(j)*J+i]) > 1e-10)
                    throw runtime_error("LD must be a symmetric correlation matrix");
        }

        // Check the dimension AFTER upstream near-duplicate compression. This
        // prevents trivially tiny prediction subsets from reaching its kernel.
        vector<int> representative(J, -1), sign(J, 1);
        vector<double> correlation(J, -1);
        findDup<double>(R.data(), round(sqrt(opt.dupThresh)*1000)/1000,
                        representative, correlation, sign);
        const int distinct = count(representative.begin(), representative.end(), -1);
        if (distinct < 20)
            throw runtime_error("Fewer than 20 representatives after DENTIST duplicate compression");

        vector<double> predicted(J, 0), prediction_r2(J, 0), residual(J, 0);
        vector<int> iterations_retained(J, 0);
        unique_ptr<bool[]> duplicate(new bool[J]());

        // The entire input is one window. Upstream cutoff is dimension + 1;
        // output indices are zero-based with an exclusive end. runDENTIST keeps
        // upstream duplicate handling, partitions, eigentruncation and iteration.
        runDENTIST<double>(N_ref, z.data(), J + 1, threads,
            predicted.data(), prediction_r2.data(), residual.data(),
            duplicate.get(), iterations_retained.data(),
            0, 0, J, R.data(), opt);

        ofstream out(argv[5]);
        if (!out) throw runtime_error("Cannot open output file");
        out << "index\tz\tpredicted_z\tprediction_r2\tstatistic\tduplicate\titerations_retained\n";
        out << setprecision(17);
        for (int i = 0; i < J; ++i) {
            const double variance = 1 - prediction_r2[i];
            const double statistic = pow(z[i] - predicted[i], 2) / variance;
            if (!isfinite(predicted[i]) || !isfinite(variance) || variance <= 0 ||
                !isfinite(statistic))
                throw runtime_error("Invalid DENTIST statistic at index " + to_string(i + 1));
            // Unlike the genomic writer, zero prediction and zero R2 are not
            // interpreted as 'outside a window': every input was passed above.
            out << i + 1 << '\t' << z[i] << '\t' << predicted[i] << '\t'
                << prediction_r2[i] << '\t' << statistic << '\t'
                << duplicate[i] << '\t' << iterations_retained[i] << '\n';
        }
        out.close();
        if (!out) throw runtime_error("Could not finish writing output");
        cout << "Whole locus: " << J << " variants; " << distinct << " representatives\n"
             << "N_ref=" << N_ref << "; iterations=" << opt.nIterations
             << "; svd_prop=" << opt.propPCtrunc
             << "; internal_p_threshold=" << opt.pValueThreshold
             << "; GWAS_group_p=" << opt.groupingPvalue_thresh
             << "; duplicate_r2=" << opt.dupThresh
             << "; genomic_control=" << opt.gcControl << '\n';
        return 0;
    } catch (const exception& error) {
        cerr << "dentist-locus: " << error.what() << '\n';
        return 1;
    }
}

// R writes native-endian doubles for this same-host subprocess. No BLD rounding.
static vector<double> read_doubles(const string& path, size_t count) {
    ifstream in(path, ios::binary | ios::ate);
    if (!in || in.tellg() != streamoff(count * sizeof(double)))
        throw runtime_error("Incorrect binary input length: " + path);
    in.seekg(0);
    vector<double> values(count);
    if (!in.read(reinterpret_cast<char*>(values.data()), count * sizeof(double)))
        throw runtime_error("Cannot read input: " + path);
    for (double value : values)
        if (!isfinite(value)) throw runtime_error("Nonfinite input: " + path);
    return values;
}
