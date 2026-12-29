#include <iomanip>
#include <algorithm>
#include <iostream>
#include <cstring>

#include <zephyr/math/calc/integrals.h>

#include <zephyr/geom/primitives/polygon.h>
#include <zephyr/geom/primitives/triangle.h>
#include <zephyr/geom/intersection.h>

namespace zephyr::geom {

inline bool bad_normal(const Vector3d& n) {
    return n.hasNaN() || n.squaredNorm() == 0.0;
}

Polygon::Polygon() = default;

Polygon::Polygon(std::initializer_list<Vector3d> vertices)
    : vs(vertices) {
    calc_params();
}

Polygon::Polygon(std::span<const Vector3d> vertices)
    : vs(vertices.begin(), vertices.end()) {
    calc_params();
}

Polygon::Polygon(std::vector<Vector3d>&& vertices)
    :vs(std::move(vertices)) {
    calc_params();
}

void Polygon::calc_params() {
    center_ = Vector3d::Zero();
    if (vs.empty()) return;
    for (const auto &v: vs) {
        center_ += v;
        if (center_.z() != 0.0) {
            plane_oxy = false;
        }
    }
    center_ /= vs.size();
}

std::vector<double> Polygon::xs() const {
    z_assert(plane_oxy, "Polygon::xs: not plain polygon");
    if (empty()) {
        return {};
    }
    std::vector<double> res(size() + 1);
    for (int i = 0; i < size(); ++i) {
        res[i] = vs[i].x();
    }
    res[size()] = vs[0].x();
    return res;
}

std::vector<double> Polygon::ys() const {
    z_assert(plane_oxy, "Polygon::ys: not plain polygon");
    if (empty()) {
        return {};
    }
    std::vector<double> res(size() + 1);
    for (int i = 0; i < size(); ++i) {
        res[i] = vs[i].y();
    }
    res[size()] = vs[0].y();
    return res;
}

Box Polygon::bbox() const {
    if (empty()) {
        return Box::Zero();
    }
    Box bbox = Box::Empty(plane_oxy ? 2 : 3);
    for (const auto &v: vs) {
        bbox.capture(v);
    }
    return bbox;
}

Vector3d Polygon::center() const {
    return center_;
}

// Компаратор для точек полигона на плоскости Oxy, упорядочивает точки
// на плоскости против часовой стрелки.
struct Comp2D {
    Comp2D(const Vector3d& center) : c(center) { }

    // Сравнение пары точек по углу
    bool operator()(const Vector3d& v1, const Vector3d& v2) const {
        double phi_a = std::atan2(v1.y() - c.y(), v1.x() - c.x());
        double phi_b = std::atan2(v2.y() - c.y(), v2.x() - c.x());
        return phi_a < phi_b;
    }
private:
    Vector3d c;   // Центральная точка
};

// Компаратор для точек полигона в пространстве, упорядочивает точки полигона
// в пространстве против часовой стрелки вокруг нормали n.
struct Comp3D {
    Comp3D(const Vector3d& c, const Vector3d& n, const Vector3d& v0)
            : c(c), n(n) {
        e_x = (v0 - c).normalized();
        e_y = n.cross(e_x);
    }

    // Проекция точек на плоскость и сравнение по углу
    bool operator()(const Vector3d& v1, const Vector3d& v2) const {
        double x1 = (v1 - c).dot(e_x);
        double y1 = (v1 - c).dot(e_y);
        double x2 = (v2 - c).dot(e_x);
        double y2 = (v2 - c).dot(e_y);

        double phi1 = std::atan2(y1, x1);
        double phi2 = std::atan2(y2, x2);
        return phi1 < phi2;
    }

private:
    Vector3d c;   // Точка плоскости
    Vector3d n;   // Нормаль к плоскости

    // Базис в плоскости
    Vector3d e_x, e_y;
};

Polygon& Polygon::sort() {
    z_assert(plane_oxy, "Polygon::sort: not plain polygon");
    Comp2D comp(center_);
    std::ranges::sort(vs, comp);
    return *this;
}

Polygon& Polygon::sort(const Vector3d& view) {
    z_assert(!plane_oxy, "Polygon::sort: plain polygon");
    Vector3d fc = center();
    Vector3d normal = (fc - view).normalized();
    Comp3D comp(fc, normal, vs.front());
    std::ranges::sort(vs, comp);
    return *this;
}

// vector product [v1, v2].z
double cross(const Vector3d& v1, const Vector3d& v2) {
    return v1.x() * v2.y() - v1.y() * v2.x();
}

// vector product [v1 - c, v2 - c].z
double cross(const Vector3d& c, const Vector3d& v1, const Vector3d& v2) {
    return (v1.x() - c.x()) * (v2.y() - c.y()) -
           (v1.y() - c.y()) * (v2.x() - c.x());
}

bool Polygon::inside(const Vector3d& p) const {
    z_assert(plane_oxy, "Polygon::inside: not plain polygon");
    obj::ray ray = {p, Vector3d{0.123, 0.346433, 0.0}};

    // even-odd rule
    int counter = 0;
    for (int i = 0; i < size(); ++i) {
        obj::segment seg = {vs[i], vs[(i + 1) % size()]};
        if (intersection2D::exist(ray, seg)) {
            ++counter;
        }
    }
    return counter % 2 > 0;
}

Vector3d Polygon::normal(const Vector3d& view) const {
    if (plane_oxy) {
        return Vector3d{0.0, 0.0, view.z() <= 0.0 ? 1.0 : -1.0};
    }

    Vector3d S = Vector3d::Zero();
    for (int i = 0; i < size(); ++i) {
        const auto &v1 = vs[i];
        const auto &v2 = vs[(i + 1) % size()];
        S += (v1 - center_).cross(v2 - center_);
    }
    if ((center_ - view).dot(S) < 0.0) {
        S *= -1.0;
    }
    return S.normalized();
}

double Polygon::area() const {
    if (plane_oxy) {
        double S = 0.0;
        for (int i = 0; i < size(); ++i) {
            const auto &v1 = vs[i];
            const auto &v2 = vs[(i + 1) % size()];
            S += cross(center_, v1, v2);
        }
        return 0.5 * S;
    }

    Vector3d S = Vector3d::Zero();
    for (int i = 0; i < size(); ++i) {
        const auto &v1 = vs[i];
        const auto &v2 = vs[(i + 1) % size()];
        S += (v1 - center_).cross(v2 - center_);
    }
    return 0.5 * S.norm();
}

Vector3d Polygon::centroid(double S) const {
    if (plane_oxy) {
        if (S == 0.0) {
            S = area();
        }

        Vector3d C = {0.0, 0.0, 0.0};
        for (int i = 0; i < size(); ++i) {
            auto &v1 = vs[i];
            auto &v2 = vs[(i + 1) % size()];

            C.x() += (v2.y() - v1.y()) * (v2.x() * v2.x() + v2.x() * v1.x() + v1.x() * v1.x());
            C.y() -= (v2.x() - v1.x()) * (v2.y() * v2.y() + v2.y() * v1.y() + v1.y() * v1.y());
        }
        C /= (6.0 * S);

        return C;
    }

    Vector3d C = Vector3d::Zero();
    double area_sum = 0.0;
    for (int i = 0; i < size(); ++i) {
        const auto &v1 = vs[i];
        const auto &v2 = vs[(i + 1) % size()];

        // барицентр и площадь треугольника
        Vector3d ci = (1.0 / 3.0) * (v1 + v2 + center_);
        double area_i = 0.5 * (v1 - center_).cross(v2 - center_).norm();
        C += ci * area_i;
        area_sum += area_i;
    }
    C /= area_sum;
    return C / area_sum;
}

double Polygon::volume_as() const {
    throw std::runtime_error("Polygon::volume_as: not implemented");
}

double Polygon::clip_area(const std::function<bool(const Vector3d&)>& inside, int N) const {
    z_assert(plane_oxy, "Polygon::clip_area: not plain polygon");
    int n = std::max(1, N / size());

    double area = 0.0;
    for (int i = 0; i < size(); ++i) {
        const auto &v1 = vs[i];
        const auto &v2 = vs[(i + 1) % size()];

        Triangle tri(center_, v1, v2);
        area += tri.clip_area(inside, n);
    }

    return area;
}

Polygon Polygon::clip(const Vector3d& p, const Vector3d& n) const {
    z_assert(plane_oxy, "Polygon::clip: not plain polygon");
    if (empty()) {
        return {};
    }

    std::vector<Vector3d> part;
    part.reserve(size() + 1);
    for (int i = 0; i < size(); ++i) {
        const auto &v1 = vs[i];
        const auto &v2 = vs[(i + 1) % size()];

        double dot1 = (v1 - p).dot(n);
        double dot2 = (v2 - p).dot(n);
        double Det = (v2 - v1).dot(n);

        // Проверяем вершину (если внутри)
        if (dot1 <= 1.0e-14) {
            part.emplace_back(v1);
        }

        // Проверяем пересечение
        if (dot1 * dot2 < 0.0) {
            part.emplace_back((dot2 * v1 - dot1 * v2) / Det);
        }
    }
    return Polygon(std::move(part));
}

/// @private
struct AnS {
    double area;   ///< Площадь отсечения
    Vector3d p1;   ///< Точка сечения
    Vector3d p2;   ///< Точка сечения
    bool tri_in;   ///< Отсекается треугольник
    bool tri_out;  ///< Остается треугольник

    // Длина сечения
    double slice() const {
        return (p2 - p1).norm();
    }
};

// Найти площадь отсечения и длину сечения (если надо)
AnS clip_area_and_slice(const Polygon& poly, const Vector3d& p, const Vector3d& n, bool slice) {
    const Vector3d nan = {NAN, NAN, NAN};
    const Vector3d zero = Vector3d::Zero();

    if (poly.empty()) {
        return {0.0, nan, nan, false};
    }

    if (bad_normal(n)) {
        if (poly.inside(p)) {
            return {poly.area(), nan, nan, false};
        }
        else {
            return {0.0, nan, nan, false};
        }
    }

    int size = poly.size();

    // Индекс стороны многоугольника, на которой первая точка снаружи,
    // а вторая внутри, sec_out_in -- пересечение
    int idx_out_in = -1;
    Vector3d sec_out_in;

    // Индекс стороны многоугольника, на которой первая точка внутри,
    // а вторая снаружи, sec_in_out -- пересечение
    int idx_in_out = -1;
    Vector3d sec_in_out;

    double dot1 = (poly[size - 1] - p).dot(n);
    for (int i2 = 0; i2 < size; ++i2) {
        const auto &v2 = poly[i2];

        double dot2 = (v2 - p).dot(n);

        // Найдено пересечение
        if (dot1 * dot2 < 0.0) {
            int i1 = (i2 - 1 + size) % poly.size();

            const auto &v1 = poly[i1];
            double Det = (v2 - v1).dot(n);

            Vector3d sec = (dot2 * v1 - dot1 * v2) / Det;
            if (dot1 <= 0.0) {
                idx_in_out = i1;
                sec_in_out = sec;
            } else {
                idx_out_in = i1;
                sec_out_in = sec;
            }
        }

        dot1 = dot2;
    }

    // Нет пересечений, полностью внутри или снаружи
    if (idx_in_out < 0 || idx_out_in < 0) {
        if (dot1 < 0.0) {
            return {poly.area(), Vector3d::Zero(), Vector3d::Zero(), false};
        }
        else {
            return {0.0, zero, zero, false};
        }
    }

    AnS res = {0.0, zero, zero, false};
    if (slice) {
        res.p1 = sec_in_out;
        res.p2 = sec_out_in;
        res.tri_in = (idx_in_out - idx_out_in + size) % size == 1;
        res.tri_out = (idx_out_in - idx_in_out + size) % size == 1;
    }

    res.area += cross(poly.center(), sec_out_in, poly[(idx_out_in + 1) % size]);
    res.area += cross(poly.center(), poly[idx_in_out], sec_in_out);
    res.area += cross(poly.center(), sec_in_out, sec_out_in);

    if (idx_in_out < idx_out_in) {
        idx_in_out += size;
    }

    for (int i = idx_out_in + 1; i < idx_in_out; ++i) {
        const auto& v1 = poly[i % size];
        const auto& v2 = poly[(i + 1) % size];
        res.area += cross(poly.center(), v1, v2);
    }

    res.area *= 0.5;

    return res;
}

double Polygon::clip_area(const Vector3d& p, const Vector3d& n) const {
    return clip_area_and_slice(*this, p, n, false).area;
}

std::tuple<Vector3d, Vector3d> minmax(const Polygon& poly, const Vector3d& n) {
    if (poly.empty()) {
        return std::make_tuple(
                Vector3d{NAN, NAN, NAN},
                Vector3d{NAN, NAN, NAN});
    }

    Vector3d min = poly[0];
    Vector3d max = poly[0];
    double min_dot = min.dot(n);
    double max_dot = min_dot;
    for (int i = 1; i < poly.size(); ++i) {
        double dot = poly[i].dot(n);
        if (dot < min_dot) {
            min = poly[i];
            min_dot = dot;
        } else if (dot > max_dot) {
            max = poly[i];
            max_dot = dot;
        }
    }

    return std::make_tuple(min, max);
}

#define COUNT_ITERATIONS 0

// Найти сечение полигона прямой методом бисекции
Vector3d find_section_bisect(const Polygon& poly, const Vector3d& n, double alpha) {
#if COUNT_ITERATIONS
    static int n_starts = 0; ++n_starts;
    static int total_iterations = 0;
#endif

    auto [v_min, v_max] = minmax(poly, n);

    // Отсекаем сразу только очень близкие к 0.0 и 1.0
    if (alpha < 1.0e-14) {
        return v_min - 0.1 * n;
    } else if (alpha > 1.0 - 1.0e-14) {
        return v_max + 0.1 * n;
    }

    double S = poly.area();

    Vector3d v_avg = 0.5 * (v_min + v_max);

    double f_min = - alpha * S;
    double f_avg = poly.clip_area(v_avg, n) - alpha * S;
    double f_max = (1.0 - alpha) * S;

    int n_iterations = 0;
    double dS = 1.0e-6 * S;
    while (f_max - f_min > dS && n_iterations < 30) {
        if (f_avg < 0.0) {
            v_min = v_avg;
            f_min = f_avg;
        } else {
            v_max = v_avg;
            f_max = f_avg;
        }

        v_avg = 0.5 * (v_min + v_max);
        f_avg = poly.clip_area(v_avg, n) - alpha * S;
        ++n_iterations;
    }
    v_avg = v_min - f_min * (v_max - v_min) / (f_max - f_min);

#if COUNT_ITERATIONS
    total_iterations += n_iterations;
    if (n_starts % 100000 == 0) {
        std::cout << std::fixed << std::setprecision(1);
        std::cout << "      avg n_iters (bisect): " << double(total_iterations) / n_starts << "\n";
    }
#endif

    return v_avg;
}

// Сходится дольше, чем метод дихотомии, почему?
// Надо ещё метод Брента попробовать
Vector3d find_section_newton(const Polygon& poly, const Vector3d& n, double alpha) {
#if COUNT_ITERATIONS
    static int n_starts = 0; ++n_starts;
    static int total_iterations = 0;
#endif
    auto [v_min, v_max] = minmax(poly, n);

    // Отсекаем сразу только очень близкие к 0.0 и 1.0
    if (alpha < 1.0e-14) {
        return v_min - 0.1 * n;
    }
    if (alpha > 1.0 - 1.0e-14) {
        return v_max + 0.1 * n;
    }

    double DV = (v_max - v_min).dot(n);
    Vector3d dv = DV * n;

    double S = poly.area();

    double x = alpha;

    AnS func = clip_area_and_slice(poly, v_min + x * dv, n, true);

    double err = std::abs(func.area / S - alpha);
    int n_iterations = 0;
    while (err > 1.0e-12 && n_iterations < 30){
        if (func.tri_in) {
            // Отсекается внутренний треугольник
            x = std::sqrt(2.0 * alpha * x * S / (DV * func.slice()));
        }
        else if (func.tri_out) {
            // Отсекается внешний треугольник
            x = 1.0 - std::sqrt(2.0 * (1.0 - alpha) * (1.0 - x) * S / (DV * func.slice()));
        }
        else {
            x -= (func.area - alpha * S) / (DV * func.slice());
        }
        x = std::max(0.0, std::min(x, 1.0));

        func = clip_area_and_slice(poly, v_min + x * dv, n, true);

        err = std::abs(func.area / S - alpha);

        ++n_iterations;
    }

#if COUNT_ITERATIONS
    total_iterations += n_iterations;
    if (n_starts % 100000 == 0) {
        std::cout << std::fixed << std::setprecision(1);
        std::cout << "      avg n_iters (newton): " << double(total_iterations) / n_starts << "\n";
    }
#endif

    if (alpha < 1.0e-14) {
        return v_min - 0.1 * n;
    }
    if (alpha > 1.0 - 1.0e-14) {
        return v_max + 0.1 * n;
    }
    return 0.5 * (func.p1 + func.p2);
}

Vector3d Polygon::find_section(const Vector3d& n, double alpha) const {
    if (empty()) {
        return Vector3d{NAN, NAN, NAN};
    }

    if (n.isZero()) {
        return center();
    }

    //return find_section_bisect(*this, n, alpha);
    return find_section_newton(*this, n, alpha);
}

// Средний угол между векторами p1 - c, p2 - c.
inline double angle_avg(const Vector3d& c, const Vector3d& p1, const Vector3d& p2) {
    return std::atan2(0.5 * (p1.y() + p2.y()) - c.y(),
                      0.5 * (p1.x() + p2.x()) - c.x());
}

// Положительный угол между векторами p1 - c, p2 - c.
inline double angle(const Vector3d& c, const Vector3d& p1, const Vector3d& p2) {
    double d_phi = std::atan2(p2.y() - c.y(), p2.x() - c.x()) -
                   std::atan2(p1.y() - c.y(), p1.x() - c.x());

    if (std::abs(d_phi) >= M_PI) {
        // перескочили через ось
        if (d_phi < 0.0) {
            d_phi += 2.0 * M_PI;
        }
        else {
            d_phi -= 2.0 * M_PI;
        }
    }
    return d_phi;
}

double Polygon::disk_clip_area(const Vector3d& c, double R) const {
    obj::circle circle{c, R};

    double res = 0.0;
    int inside = 0;   // число граней полностью внутри
    int outside = 0;  // число граней полностью снаружи
    for (int i = 0; i < size(); ++i) {
        const auto &v1 = vs[i];
        const auto &v2 = vs[(i + 1) % size()];

        auto sec = intersection2D::find(circle, obj::segment{v1, v2});

        auto inner = [this, &c, &R](const Vector3d& p1, const Vector3d& p2) -> double {
            return cross(center_, p1, p2);
        };

        auto outer = [this, &c, &R](const Vector3d& p1, const Vector3d& p2) -> double {
            return R * R * angle(c, p1, p2) + cross(p2 - p1, center_ - c);
        };

        double part = 0.0;
        if (sec.exist) {
            if (sec.t1 < 0.0) {
                if (sec.t2 < 0.0) {
                    // t1 < t2 < 0.0
                    part = outer(v1, v2);
                    ++outside;
                }
                else if (sec.t2 < 1.0) {
                    // t1 < 0.0 < t2 < 1.0
                    part = inner(v1, sec.p2) + outer(sec.p2, v2);
                }
                else {
                    // t1 < 0.0 < 1.0 < t2
                    part = inner(v1, v2);
                    ++inside;
                }
            }
            else if (sec.t1 < 1.0) {
                if (sec.t2 < 1.0) {
                    // 0.0 < t1 < t2 < 1.0
                    part = outer(v1, sec.p1) + inner(sec.p1, sec.p2) + outer(sec.p2, v2);
                }
                else {
                    // 0.0 < t1 < 1.0 < t2
                    part = outer(v1, sec.p1) + inner(sec.p1, v2);
                }
            }
            else {
                // 1.0 < t1 < t2
                part = outer(v1, v2);
                ++outside;
            }
        }
        else {
            // Нет пересечений
            part = outer(v1, v2);
            ++outside;
        }

        res += 0.5 * part;
    }

    double S = this->area();
    res = std::max(0.0, std::min(res, S));
    if (outside == this->size()) {
        return 0.0;
    }
    if (inside == this->size()) {
        return S;
    }
    return res;
}

Vector3d Polygon::disk_clip_normal(const Vector3d& c, double R) const {
    obj::circle circle{c, R};

    // Ищем точку снаружи
    int out_idx = 0;
    while (out_idx < size() && (vs[out_idx] - c).norm() < R) {
        ++out_idx;
    }

    // Все точки внутри
    if (out_idx == size()) {
        return Vector3d::Zero();
    }

    // Ищем пересечения
    std::vector<Vector3d> inout;
    for (int i = out_idx; i < out_idx + size(); ++i) {
        obj::segment segment{
            vs[i % size()],
                vs[(i + 1) % size()]
        };

        auto sec = intersection2D::find(circle, segment);

        if (sec.exist) {
            if (0.0 <= sec.t1 && sec.t1 < 1.0) {
                inout.push_back(sec.p1);
            }
            if (0.0 <= sec.t2 && sec.t2 < 1.0) {
                inout.push_back(sec.p2);
            }
        }
    }

    // Нет пересечений
    if (inout.empty()) {
        return Vector3d::Zero();
    }

    inout.insert(inout.begin(), inout.back());
    inout.pop_back();

    if (inout.size() % 2 != 0) {
        //throw std::runtime_error("Something is wrong");
    }

    double phi = 0.0;
    double max_delta = 0.0;
    for (int i = 0; i < size() / 2; i += 2) {
        Vector3d &v1 = inout[2 * i];
        Vector3d &v2 = inout[2 * i + 1];

        double dphi = angle(c, v1, v2);
        bool wide = cross(c, v1, v2) < 0.0;

        if (wide) {
            dphi += 2.0 * M_PI;
        }

        if (dphi > max_delta) {
            max_delta = dphi;
            phi = angle_avg(c, v1, v2);

            if (wide) {
                phi += M_PI;
            }
        }
    }

    return {std::cos(phi), std::sin(phi), 0.0};
}

Vector3d Polygon::line_section(const Vector3d& r0, Vector3d dir) const {
    z_assert(plane_oxy, "Polygon::line_section: not plain polygon");
    z_assert(r0.z() == 0.0 && dir.z() == 0.0, "Polygon::line_section: assuming line in Oxy plane");

    Vector3d nan_vec{NAN, NAN, NAN};

    const int n = vs.size();
    if (n < 3) return nan_vec;

    // Работаем в 2D (плоскость Oxy)
    // Параметризация прямой: P(t) = r0 + t * dir
    // Для каждого ребра (A, B) найдём пересечение с прямой.
    // Так как полигон выпуклый, прямая пересекает его ровно в 0 или 2 точках
    // (либо касается — тогда 1 точка, что тоже валидно как вырожденное сечение).

    // Направление должно быть ненулевым в плоскости Oxy
    if (dir.isZero()) {
        return nan_vec;
    }
    dir.normalize();

    bool found = false;
    double t_min =  std::numeric_limits<double>::infinity();
    double t_max = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i) {
        const Vector3d& v1 = vs[i];
        const Vector3d& v2 = vs[(i + 1) % n];

        const double eps = 1.0e-12 * (v2 - v1).norm();

        const double s1 = (v1 - r0).cross(dir).z();
        const double s2 = (v2 - r0).cross(dir).z();

        // Ребро целиком на прямой
        if (std::abs(s1) < eps && std::abs(s2) < eps) {
            double t1 = (v1 - r0).dot(dir);
            double t2 = (v2 - r0).dot(dir);
            t_min = std::min({t_min, t1, t2});
            t_max = std::max({t_max, t1, t2});
            found = true;
            continue;
        }

        // Вершина A на прямой (учитываем один раз — на ребре i,
        // чтобы не задвоить с предыдущим ребром; для min/max это не критично,
        // но чище)
        if (std::abs(s1) < eps) {
            double t1 = (v1 - r0).dot(dir);
            t_min = std::min(t_min, t1);
            t_max = std::max(t_max, t1);
            found = true;
        }

        // Строгое пересечение ребра с прямой
        if ((s1 > eps && s2 < -eps) || (s1 < -eps && s2 > eps)) {
            double u = s1 / (s1 - s2);
            Vector3d v = v1 + u * (v2 - v1);
            double t = (v - r0).dot(dir);
            t_min = std::min(t_min, t);
            t_max = std::max(t_max, t);
            found = true;
        }
    }

    if (!found) return nan_vec;

    Vector3d center = r0 + 0.5 * (t_min + t_max) * dir;
    center.z() = 0.0;
    return center;
}

double Polygon::volume_fraction(
        const std::function<bool(const Vector3d&)>& inside,
        int n_points) const {
    int n = std::max(n_points / size(), 1);
    double res = 0.0;
    for (int i = 0; i < size(); ++i) {
        int j = (i + 1) % size();
        Triangle tri(vs[i], vs[j], center_);
        res += tri.volume_fraction(inside, n) * tri.area();
    }
    return res / area();
}

double Polygon::integrate_low(const std::function<double(const Vector3d&)>& func, int n) const {
    double res = 0.0;
    for (int i = 0; i < size(); ++i) {
        int j = (i + 1) % size();
        Triangle tri(vs[i], vs[j], center_);
        res += tri.integrate_low(func, n);
    }
    return res;
}

double Polygon::integrate_mid(const std::function<double(const Vector3d&)>& func, int n) const {
    double res = 0.0;
    for (int i = 0; i < size(); ++i) {
        int j = (i + 1) % size();
        Triangle tri(vs[i], vs[j], center_);
        res += tri.integrate_mid(func, n);
    }
    return res;
}

double Polygon::integrate_high(const std::function<double(const Vector3d&)>& func, int n) const {
    double res = 0.0;
    for (int i = 0; i < size(); ++i) {
        int j = (i + 1) % size();
        Triangle tri(vs[i], vs[j], center_);
        res += tri.integrate_high(func, n);
    }
    return res;
}

double Polygon::integrate_extra(const std::function<double(const Vector3d&)>& func, int n) const {
    double res = 0.0;
    for (int i = 0; i < size(); ++i) {
        int j = (i + 1) % size();
        Triangle tri(vs[i], vs[j], center_);
        res += tri.integrate_extra(func, n);
    }
    return res;
}

std::ostream& operator<<(std::ostream& os, const Polygon& poly) {
    if (poly.empty()) {
        os << "{ }";
        return os;
    }

    os << std::scientific << std::setprecision(6);

    os << "{\n";
    for (int i = 0; i < poly.size() - 1; ++i) {
        os << "    { " << poly[i].x() << ", " << poly[i].y() << ", " << poly[i].z() << " },\n";
    }
    Vector3d last = poly[poly.size() - 1];
    os << "    { " << last.x() << ", " << last.y() << ", " << last.z() << " }\n";
    os << "};";
    return os;
}

} // namespace zephyr::geom