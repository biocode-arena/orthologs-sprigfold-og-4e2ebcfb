#include "groups.h"

int main(int argc, char** argv) {
    if (argc != 4) {
        cerr << "Usage: run.sh proteomes.tar out.tsv threads\n";
        return 1;
    }
    try {
        omp_set_dynamic(0);
        omp_set_num_threads(max(1, atoi(argv[3])));
        read_input(argv[1]);
        prepare();

        // The index, seed lists, and full alignment records are each
        // temporary. Only normalized similarities are needed for grouping.
        Network net(compare_all(candidates()));
        Partition part(net);
        part.solve();
        part.groups.write(argv[2]);
    } catch (const exception& e) {
        cerr << "SprigFold OG: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
