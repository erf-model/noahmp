// ---------------------------------------------------------------------------
// test_setup_file -- NoahmpIO_type::SetSetupFileIfUnset, through the public C++ API.
//
// A host that starts a level from a wrfinput file of its own (ERF with
// erf.init_type = WRFInput) can hand that file to Noah-MP when namelist.erf leaves
// ERF_SETUP_FILE_0<lev+1> empty; a name the namelist gives is kept. Checked by what
// ReadLandHeader then opens: the synthetic wrfinput this test writes exists, and the
// other name used here does not, so a header read of the wrong file would abort.
// ---------------------------------------------------------------------------
#include <NoahmpIO.H>
#include <fstream>
#include <sstream>
#include <string>
#include "test_util.H"

extern "C" {
    int  noahmp_test_mpi_init_c();
    void noahmp_test_mpi_finalize_c();
    void noahmp_test_make_wrfinput_c(const char* path, int plen, int nx, int ny, int nsoil);
}

// namelist.erf as staged, with its ERF_SETUP_FILE_01 line replaced by setup_line
static void write_namelist(const std::string& staged, const std::string& setup_line) {
    std::istringstream in(staged);
    std::ofstream out("namelist.erf");
    std::string line;
    while (std::getline(in, line)) {
        if (line.find("ERF_SETUP_FILE_01") != std::string::npos) {
            if (!setup_line.empty()) out << setup_line << "\n";
        } else {
            out << line << "\n";
        }
    }
}

// One level-0 block through ReadNamelist, the setter and ReadLandHeader; returns what
// the setter returned for the first and the second name.
static void run_block(const std::string& first, const std::string& second,
                      int comm, bool& set_first, bool& set_second) {
    NoahmpIO_vector vec;
    vec.resize(1, /*level=*/0);
    NoahmpIO_type& nio = vec[0];
    nio.blkid = 0;
    nio.level = 0;
    nio.ScalarInitDefault();
    nio.rank = 0;
    nio.comm = comm;
    nio.ReadNamelist();
    set_first  = nio.SetSetupFileIfUnset(0, first);
    set_second = nio.SetSetupFileIfUnset(0, second);
    nio.ReadLandHeader();     // aborts unless the name kept is a readable wrfinput
}

int main() {
    const int comm = noahmp_test_mpi_init_c();
    const std::string path = "test_setup_file.nc";
    noahmp_test_make_wrfinput_c(path.c_str(), int(path.size()), 4, 4, 4);

    std::string staged;
    {
        std::ifstream in("namelist.erf");
        std::stringstream ss;
        ss << in.rdbuf();
        staged = ss.str();
    }
    CHECK(staged.find("ERF_SETUP_FILE_01") != std::string::npos);

    bool set_first = false, set_second = false;

    // No ERF_SETUP_FILE_01: the first name is set, and then kept
    write_namelist(staged, "");
    run_block(path, "no_such_file.nc", comm, set_first, set_second);
    CHECK(set_first);
    CHECK(!set_second);

    // ERF_SETUP_FILE_01 names the file: the namelist's name is kept
    write_namelist(staged, " ERF_SETUP_FILE_01 = \"" + path + "\"");
    run_block("no_such_file.nc", "no_such_file.nc", comm, set_first, set_second);
    CHECK(!set_first);
    CHECK(!set_second);

    noahmp_test_mpi_finalize_c();
    TEST_SUMMARY("test_setup_file");
}
