/// @file smf_test_3D.cpp
/// @brief Сферический взрыв на трехмерной декартовой сетке.
#include <iostream>
#include <iomanip>

#include <zephyr/phys/tests/test_3D.h>

#include <zephyr/math/solver/sm_fluid.h>

#include <zephyr/io/pvd_file.h>
#include <zephyr/io/csv_file.h>

#include <zephyr/utils/mpi.h>
#include <zephyr/utils/threads.h>
#include <zephyr/utils/stopwatch.h>
#include <zephyr/utils/pyplot.h>

using namespace zephyr::io;
using namespace zephyr::phys;
using namespace zephyr::math;
using namespace zephyr::math::smf;

using zephyr::geom::generator::Cuboid;
using zephyr::mesh::Mesh;
using zephyr::mesh::Cell;
using zephyr::math::SmFluid;
using zephyr::utils::mpi;
using zephyr::utils::threads;
using zephyr::utils::Stopwatch;

// Критерий адаптации подобран под задачу.
// Адаптация ячеек с плотностью выше 1.5.
void set_flags(Mesh &mesh, Storable<PState> z) {
    if (!mesh.adaptive()) return;

    mesh.for_each([z](Cell cell) {
        const double threshold = 1.5;

        if (cell[z].density > threshold) {
            cell.set_flag(1);
            return;
        }
        for (auto face: cell.faces()) {
            if (face.neib(z).density > threshold) {
                cell.set_flag(1);
                return;
            }
        }
        cell.set_flag(-1);
    });
}

void plot_density_overline(SedovBlast3D& test, Mesh& mesh, const SmFluid& solver, double t) {
    using namespace zephyr::utils;

    // Будем сносить с интерполяцией
    solver.compute_grad(mesh);

    auto z = solver.part.init;
    auto d_dx = solver.part.d_dx;
    auto d_dy = solver.part.d_dy;

    Vector3d v1 = {0.0, 0.0, 0.0};
    Vector3d v2 = {1.0, 0.997435, 0.974927};
    auto overline = mesh.local_cells().overline(v1, v2);

    index_t n = overline.indices.size();
    std::vector<double> rs(n);
    std::vector<double> rho_num(n);
    std::vector<double> rho_exact(n);
    for (index_t i = 0; i < n; ++i) {
        Cell cell = mesh[overline.indices[i]];
        Vector3d c = cell.center();
        Vector3d p = overline.points[i];

        rs[i] = p.norm();
        rho_exact[i] = test.density_t(p, t);
        rho_num[i] = cell[z].density + cell[d_dx].density * (p - c).x() + cell[d_dy].density * (p - c).y();
    }

    pyplot plt;
    plt.figure({.figsize={6.0, 4.0}, .dpi=175});
    plt.plot(rs, rho_exact, {line_options{.linestyle="solid", .linewidth=0.5, .color="black", .label="Exact solution"}});
    plt.plot(rs, rho_num, {line_options{.linestyle="dashed", .linewidth=1.5, .color="tab:blue", .marker=".", .label="Numerical"}});
    plt.xlim(0.0, 1.1);
    plt.xlabel("r");
    plt.ylabel("Density");
    plt.grid(true);
    plt.legend();
    plt.tight_layout();
    plt.show();
}

int main(int argc, char** argv) {
    mpi::handler handler(argc, argv);
    threads::init(argc, argv);
    threads::info();

    // Тестовая задача
    SedovBlast3D test({.gamma=1.4, .rho0=1.0, .E=1.0});

    // Уравнение состояния
    Eos::Ptr eos = test.get_eos();

    // Генератор сетки
    //Cuboid gen = Cuboid(test.xmin(), test.xmax(),
    //                    test.ymin(), test.ymax(),
    //                    test.zmin(), test.zmax());
    Cuboid gen = Cuboid(0.0, test.xmax(),
                        0.0, test.ymax(),
                        0.0, test.zmax());
    gen.set_nx(10);
    gen.set_boundaries(test.boundaries());

    // Создать сетку
    Mesh mesh(gen);

    // Создать решатель
    SmFluid solver(eos);
    solver.set_accuracy(2);
    solver.set_CFL(0.5);
    solver.set_limiter("MC");
    solver.set_method(Fluxes::HLLC_M);

    // Добавляем типы на сетку, выбираем основной слой
    auto data = solver.add_types(mesh);
    auto z = data.init;

    // Настройка сетки
    mesh.set_decomposition("XYZ");
    mesh.set_max_level(4);
    mesh.set_distributor(solver.distributor());

    // Начальные данные
    auto init_cells = [&](Mesh& mesh) {
        mesh.for_each([&](Cell& cell) {
            Vector3d r = cell.center();
            cell[z].density  = test.density(r);
            cell[z].velocity = test.velocity(r);
            cell[z].pressure = std::max(test.pressure(r), 1.0e-3);
            cell[z].energy   = eos->energy_rP(cell[z].density, cell[z].pressure);
        });
    };

    // Файл для записи
    PvdFile pvd("mesh", "output");
    pvd.options.unique_nodes = true;

    size_t n_step = 0;
    double curr_time = test.init_time;
    double next_write = test.init_time;

    // Переменные для сохранения
    pvd.variables = {"level"};
    pvd.variables += {"rho", [z](Cell& cell) -> double { return cell[z].density; }};
    pvd.variables += {"vr",  [z](Cell& cell) -> double { return cell[z].velocity.norm(); }};
    pvd.variables += {"p",   [z](Cell& cell) -> double { return cell[z].pressure; }};
    pvd.variables += {"e",   [z](Cell& cell) -> double { return cell[z].energy; }};
    pvd.variables += {"rho_exact",
                      [&test, &curr_time](const Cell &cell) -> double {
                          return test.density_t(cell.center(), curr_time);
                      }};
    pvd.variables += {"vr_exact",
                      [&test, &curr_time](const Cell  &cell) -> double {
                          return test.velocity_t(cell.center(), curr_time).norm();
                      }};
    pvd.variables += {"p_exact",
                      [&test, &curr_time](const Cell &cell) -> double {
                          return test.pressure_t(cell.center(), curr_time);
                      }};
    pvd.variables += {"e_exact",
                      [&test, &curr_time](const Cell &cell) -> double {
                          return test.energy_t(cell.center(), curr_time);
                      }};

    // Инициализация начальными данными
    for (int k = 0; k < mesh.max_level() + 3; ++k) {
        init_cells(mesh);
        set_flags(mesh, z);
        mesh.refine();
    }
    init_cells(mesh);

    Stopwatch sw_update;
    Stopwatch sw_flags;
    Stopwatch sw_grad;
    Stopwatch sw_refine;
    Stopwatch sw_write;

    test.finish = 0.5;

    Stopwatch elapsed(true);
    while (curr_time < test.max_time()) {
        sw_write.resume();
        if (n_step % 10 == 0) {
            mpi::cout << "\tStep: " << std::setw(6) << n_step << ";"
                      << "\tTime: " << std::setw(10) << std::setprecision(5) << curr_time << "\n";
        }
        if (curr_time >= next_write) {
            pvd.save(mesh, curr_time);
            next_write += test.max_time() / 50;
        }
        sw_write.stop();

        // Точное завершение в end_time
        solver.set_max_dt(test.max_time() - curr_time);

        // Обновляем слои
        sw_update.resume();
        solver.update(mesh);
        sw_update.stop();

        sw_flags.resume();
        mesh.sync(z);
        set_flags(mesh, z);
        sw_flags.stop();

        // Для переноса по градиентам
        sw_grad.resume();
        solver.compute_grad(mesh);
        sw_grad.stop();

        sw_refine.resume();
        mesh.refine();
        sw_refine.stop();

        curr_time += solver.dt();
        n_step += 1;
    }
    elapsed.stop();
    pvd.save(mesh, curr_time);

    mpi::cout << "\nElapsed time:   " << elapsed.extended_time()
              << " ( " << elapsed.milliseconds() << " ms)\n";

    mpi::cout << "  Write time:   " << sw_write.extended_time()
              << " ( " << sw_write.milliseconds() << " ms)\n";
    mpi::cout << "  Update time:  " << sw_update.extended_time()
              << " ( " << sw_update.milliseconds() << " ms)\n";
    mpi::cout << "  Flags  time:  " << sw_flags.extended_time()
              << " ( " << sw_flags.milliseconds() << " ms)\n";
    mpi::cout << "  Gradient   :  " << sw_grad.extended_time()
              << " ( " << sw_grad.milliseconds() << " ms)\n";
    mpi::cout << "  Refine time:  " << sw_refine.extended_time()
              << " ( " << sw_refine.milliseconds() << " ms)\n";

    // matplotlib plot density overline
    plot_density_overline(test, mesh, solver, curr_time);
    return 0;
}
