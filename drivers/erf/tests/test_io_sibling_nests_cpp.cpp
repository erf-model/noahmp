// ---------------------------------------------------------------------------
// test_io_sibling_nests_cpp -- multi-nest (disjoint sibling WRF nests on the
// same AMR level) through the PUBLIC C++ API.
//
// Exercises:
//   * Per-block SetSetupFile() + SetGridOffset() on level 1 with two disjoint
//     sibling wrfinput files of DIFFERENT dimensions (4x4 and 6x4) and
//     non-zero parent-derived offsets ((438, 471) and (474, 441)).
//   * Interleaved block IDs across nests (blkid 0 & 2 -> nest 0, blkid 1 ->
//     nest 1), proving is_first / is_last NetCDF lifecycle does not rely on
//     blkid == 0 or blkid == maxblocks - 1.
//   * Per-nest WriteLand -> lnd00000/Level_1_0.nc (4x4) and Level_1_1.nc (6x4).
//   * Per-nest WriteRestart / ReadRestart -> rst_sib/Level_1_0.nc and
//     Level_1_1.nc with bit-for-bit restoration of TSK, TSLB, and SMOIS on
//     all 3 blocks after stepping with distinct per-nest forcing.
// ---------------------------------------------------------------------------
#include <NoahmpIO.H>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>
#include "test_util.H"

extern "C" {
    int  noahmp_test_mpi_init_c();
    void noahmp_test_mpi_finalize_c();
    void noahmp_test_make_wrfinput_c(const char* path, int plen, int nx, int ny, int nsoil);
    void noahmp_test_set_time_c(int level, int blkid, int yr, noahmp_real julian);
}

static bool file_exists(const std::string& p) {
    std::ifstream in(p, std::ios::binary);
    return in.good();
}

static void stage_forcing(NoahmpIO_type& nio, noahmp_real swdown, noahmp_real tair) {
    for (int j = nio.ystart; j <= nio.yend; ++j) {
        for (int i = nio.xstart; i <= nio.xend; ++i) {
            nio.T_PHY(i, 1, j)   = tair;
            nio.QV_CURR(i, 1, j) = noahmp_real(0.006);
            nio.U_PHY(i, 1, j)   = noahmp_real(3.0);
            nio.V_PHY(i, 1, j)   = noahmp_real(1.0);
            nio.P8W(i, 1, j)     = noahmp_real(1.0e5);
            nio.DZ8W(i, 1, j)    = noahmp_real(20.0);
            nio.SWDOWN(i, j)     = swdown;
            nio.GLW(i, j)        = noahmp_real(340.0);
            nio.COSZEN(i, j)     = noahmp_real(0.6);
            nio.RAINBL(i, j)     = noahmp_real(0.0);
            nio.SR(i, j)         = noahmp_real(0.0);
            nio.MP_RAINNC(i, j)  = noahmp_real(0.0);
            nio.MP_SNOW(i, j)    = noahmp_real(0.0);
            nio.MP_GRAUP(i, j)   = noahmp_real(0.0);
            nio.MP_HAIL(i, j)    = noahmp_real(0.0);
        }
    }
}

struct BlockSpec {
    int blkid;
    int nest_id;
    std::string file;
    int xoff, yoff;
    int x0, x1, y0, y1;
    noahmp_real swdown;
    noahmp_real tair;
};

int main() {
    const int comm = noahmp_test_mpi_init_c();
    const int level = 1;
    const int nsoil = 4;

    const std::string f0 = "wrfinput_sib0.nc"; // 4 x 4
    const std::string f1 = "wrfinput_sib1.nc"; // 6 x 4
    noahmp_test_make_wrfinput_c(f0.c_str(), int(f0.size()), 4, 4, nsoil);
    noahmp_test_make_wrfinput_c(f1.c_str(), int(f1.size()), 6, 4, nsoil);

    // Interleaved block IDs: blkid 0 & 2 belong to nest 0, blkid 1 belongs to nest 1.
    const std::vector<BlockSpec> specs = {
        {0, 0, f0, 438, 471, 438, 439, 471, 474, noahmp_real(350.0), noahmp_real(288.0)},
        {1, 1, f1, 474, 441, 474, 479, 441, 444, noahmp_real(700.0), noahmp_real(296.0)},
        {2, 0, f0, 438, 471, 440, 441, 471, 474, noahmp_real(350.0), noahmp_real(288.0)},
    };

    NoahmpIO_vector vec;
    vec.resize(specs.size(), level);

    for (const auto& s : specs) {
        NoahmpIO_type& nio = vec[s.blkid];
        nio.blkid = s.blkid;
        nio.level = level;
        nio.ScalarInitDefault();
        nio.rank = 0;
        nio.comm = comm;

        nio.ReadNamelist();
        CHECK_EQ(nio.nsoil, nsoil);

        nio.SetSetupFile(s.file);
        nio.SetGridOffset(s.xoff, s.yoff);
        nio.ReadLandHeader();

        nio.xstart = s.x0; nio.xend = s.x1; nio.ystart = s.y0; nio.yend = s.y1;
        nio.ids = s.x0; nio.ide = s.x1; nio.jds = s.y0; nio.jde = s.y1; nio.kds = 1; nio.kde = 2;
        nio.its = s.x0; nio.ite = s.x1; nio.jts = s.y0; nio.jte = s.y1; nio.kts = 1; nio.kte = 2;
        nio.ims = s.x0; nio.ime = s.x1; nio.jms = s.y0; nio.jme = s.y1; nio.kms = 1; nio.kme = 2;

        noahmp_test_set_time_c(level, s.blkid, 2023, noahmp_real(229.0));

        nio.VarInitDefault();
        nio.ReadTable();
        nio.ReadLandMain();
        nio.InitMain();
    }

    // Write per-nest initial land plotfiles: nest 0 (blkids 0, 2) and nest 1 (blkid 1).
    for (int nest = 0; nest < 2; ++nest) {
        std::vector<int> ids;
        for (const auto& s : specs) {
            if (s.nest_id == nest) ids.push_back(s.blkid);
        }
        for (std::size_t k = 0; k < ids.size(); ++k) {
            vec[ids[k]].WriteLand(0, k == 0, k + 1 == ids.size(), nest);
        }
    }
    CHECK(file_exists("lnd00000/Level_1_0.nc"));
    CHECK(file_exists("lnd00000/Level_1_1.nc"));
    CHECK(!file_exists("lnd00000/Level_1.nc"));

    // Advance 2 steps with distinct forcing per nest.
    for (int it = 1; it <= 2; ++it) {
        for (const auto& s : specs) {
            NoahmpIO_type& nio = vec[s.blkid];
            stage_forcing(nio, s.swdown, s.tair);
            nio.itimestep = it;
            nio.DriverMain();
        }
    }

    // Verify the two nests evolved differently and remain finite & physical.
    CHECK(std::isfinite(double(vec[0].TSK(438, 471))));
    CHECK(std::isfinite(double(vec[1].TSK(474, 441))));
    CHECK(std::isfinite(double(vec[2].TSK(441, 474))));
    CHECK(vec[1].TSK(474, 441) > vec[0].TSK(438, 471));

    // Snapshot TSK, TSLB, and SMOIS on all 3 blocks before checkpointing.
    std::vector<std::vector<noahmp_real>> snap_tsk(specs.size()), snap_tslb(specs.size()), snap_smois(specs.size());
    for (const auto& s : specs) {
        NoahmpIO_type& nio = vec[s.blkid];
        for (int j = s.y0; j <= s.y1; ++j) {
            for (int i = s.x0; i <= s.x1; ++i) {
                snap_tsk[s.blkid].push_back(nio.TSK(i, j));
                for (int k = 1; k <= nsoil; ++k) {
                    snap_tslb[s.blkid].push_back(nio.TSLB(i, k, j));
                    snap_smois[s.blkid].push_back(nio.SMOIS(i, k, j));
                }
            }
        }
    }

    // Write per-nest restart files.
    const std::string rdir = "rst_sib";
    for (int nest = 0; nest < 2; ++nest) {
        std::vector<int> ids;
        for (const auto& s : specs) {
            if (s.nest_id == nest) ids.push_back(s.blkid);
        }
        for (std::size_t k = 0; k < ids.size(); ++k) {
            vec[ids[k]].WriteRestart(rdir, k == 0, k + 1 == ids.size(), nest);
        }
    }
    CHECK(file_exists(rdir + "/Level_1_0.nc"));
    CHECK(file_exists(rdir + "/Level_1_1.nc"));
    CHECK(!file_exists(rdir + "/Level_1.nc"));

    // Overwrite live state with sentinel values, then restore via ReadRestart.
    for (const auto& s : specs) {
        NoahmpIO_type& nio = vec[s.blkid];
        for (int j = s.y0; j <= s.y1; ++j) {
            for (int i = s.x0; i <= s.x1; ++i) {
                nio.TSK(i, j) = noahmp_real(-999.0);
                for (int k = 1; k <= nsoil; ++k) {
                    nio.TSLB(i, k, j)  = noahmp_real(-999.0);
                    nio.SMOIS(i, k, j) = noahmp_real(-999.0);
                }
            }
        }
    }

    for (int nest = 0; nest < 2; ++nest) {
        std::vector<int> ids;
        for (const auto& s : specs) {
            if (s.nest_id == nest) ids.push_back(s.blkid);
        }
        for (std::size_t k = 0; k < ids.size(); ++k) {
            vec[ids[k]].ReadRestart(rdir, k == 0, k + 1 == ids.size(), nest);
        }
    }

    // Assert bit-for-bit restoration across all 3 blocks and both nests.
    bool exact_ok = true;
    for (const auto& s : specs) {
        NoahmpIO_type& nio = vec[s.blkid];
        std::size_t idx2 = 0, idx3 = 0;
        for (int j = s.y0; j <= s.y1; ++j) {
            for (int i = s.x0; i <= s.x1; ++i, ++idx2) {
                if (nio.TSK(i, j) != snap_tsk[s.blkid][idx2]) exact_ok = false;
                for (int k = 1; k <= nsoil; ++k, ++idx3) {
                    if (nio.TSLB(i, k, j)  != snap_tslb[s.blkid][idx3])  exact_ok = false;
                    if (nio.SMOIS(i, k, j) != snap_smois[s.blkid][idx3]) exact_ok = false;
                }
            }
        }
    }
    CHECK(exact_ok);

    noahmp_test_mpi_finalize_c();
    TEST_SUMMARY("test_io_sibling_nests_cpp");
}
