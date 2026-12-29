/// @file smf_test_axial.cpp
/// @brief Сферический взрыв на двумерной адаптивной сетке с осевой симметрией.

#include <iostream>
#include <iomanip>

#include <zephyr/geom/generator/rectangle.h>
#include <zephyr/math/solver/sm_fluid.h>
#include <zephyr/phys/tests/test_3D.h>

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

using zephyr::geom::generator::Rectangle;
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
    Vector3d v2 = {1.0, 0.997435, 0.0};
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
    plt.plot(rs, rho_num, {line_options{.linestyle="dashed", .linewidth=1.5, .color="tab:blue", .label="Numerical"}});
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

    // Генератор сетки (с граничными условиями) дает тест,
    // число ячеек можно задать
    Rectangle gen(test.xmin(), test.xmax(), test.ymin(), test.ymax());
    gen.set_boundaries({.left=Boundary::WALL, .right=Boundary::ZOE,
                        .bottom=Boundary::WALL, .top=Boundary::ZOE});
    gen.set_nx(100);
    gen.set_axial(true);

    // Создать сетку
    Mesh mesh(gen);

    // Создать решатель
    SmFluid solver(eos);
    solver.set_axial(true);
    solver.set_accuracy(2);
    solver.set_CFL(0.5);
    solver.set_limiter("minmod");
    solver.set_method(Fluxes::HLL);

    // Добавляем типы на сетку, выбираем основной слой
    auto data = solver.add_types(mesh);
    auto z = data.init;

    // Настройка сетки
    mesh.set_decomposition("XY");
    mesh.set_max_level(3);
    mesh.set_distributor(solver.distributor());

    // Начальные данные
    auto init_cells = [&](Mesh& mesh) {
        mesh.for_each([&](Cell& cell) {
            Vector3d r = cell.center();
            cell[z].density  = test.density (r);
            cell[z].velocity = test.velocity(r);
            cell[z].pressure = std::max(test.pressure(r), 1.0e-3);
            cell[z].energy   = eos->energy_rP(cell[z].density, cell[z].pressure);
        });
    };

    // Файл для записи
    PvdFile pvd("mesh", "output");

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
    mesh.prebalancing(15);
    init_cells(mesh);

    Stopwatch elapsed(true);
    while (curr_time < test.max_time()) {
        if (curr_time >= next_write) {
            mpi::cout << "\tStep: " << std::setw(6) << n_step << ";"
                      << "\tTime: " << std::setw(8) << std::setprecision(3) << curr_time << "\n";

            pvd.save(mesh, curr_time);
            next_write += test.max_time() / 200;
        }

        // Балансировка сетки
        if (n_step % 20 == 0) {
            mesh.balancing();
            mesh.redistribute(z);
        }

        // Точное завершение в end_time
        solver.set_max_dt(test.max_time() - curr_time);

        // Обновляем слои
        solver.update(mesh);
        set_flags(mesh, z);
        solver.compute_grad(mesh);
        mesh.refine();

        curr_time += solver.dt();
        n_step += 1;
    }
    pvd.save(mesh, curr_time);
    elapsed.stop();

    mpi::cout << "\nElapsed time:   " << elapsed.extended_time()
              << " ( " << elapsed.milliseconds() << " ms)\n";

    // matplotlib plot density overline
    plot_density_overline(test, mesh, solver, curr_time);
    return 0;
}
