#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>


//  Настройки профиля и расчётной области

static const char*   NACA_DIGITS  = "0012";   
static const double  CHORD        = 1.0;
static const double  ALPHA_DEG    = 0.0;      

// Прямоугольник
static const double  LX_LEFT      = 2.0;
static const double  LX_RIGHT     = 3.0;
static const double  LY           = 2.0;

// Функция размера
static const double  H_WALL       = 0.025;    // у стенки
static const double  H_FAR        = 0.18;     // вдали
static const double  D_BLEND      = 0.9;      // дистанция перехода

// Упаковка сфер
static const int     N_INNER      = 3500;     // начальных внутренних точек
static const int     N_ITER       = 700;      // итераций max
static const double  DT           = 0.35;     // начальный шаг
static const double  DT_DECAY     = 0.9970;   // затухание шага за итерацию
static const double  K_SPRING     = 1.0;      // жёсткость пружины
static const double  EPS_CONV     = 3e-4;     // порог сходимости
static const int     N_SMOOTH     = 4;        // итераций Laplacian-сглаживания     
static const double  R_NEIGH      = 2.8;      // радиус поиска соседей (в d0)

// Дискретизация границ
static const int     N_AIRFOIL    = 130;      // узлов на профиле
static const int     N_BOX_SIDE   = 45;       // узлов на каждой стороне


//  Базовые типы
struct Vec2 {
    double x, y;
    Vec2() : x(0), y(0) {}
    Vec2(double x, double y) : x(x), y(y) {}
    Vec2 operator+(const Vec2& o) const { return {x+o.x, y+o.y}; }
    Vec2 operator-(const Vec2& o) const { return {x-o.x, y-o.y}; }
    Vec2 operator*(double s)      const { return {x*s, y*s}; }
    Vec2& operator+=(const Vec2& o){ x+=o.x; y+=o.y; return *this; }
    double dot(const Vec2& o)     const { return x*o.x + y*o.y; }
    double norm()                 const { return std::sqrt(x*x + y*y); }
    double norm2()                const { return x*x + y*y; }
    Vec2   normalized()           const { double n=norm(); return {x/n, y/n}; }
};

struct Triangle {
    int v[3];   // индексы вершин (0-based)
};

struct EdgeBC {
    int v0, v1;   // 0-based
    int tag;      // 10/11/12
};

//  NACA профиль
static std::vector<Vec2> make_naca4(const char* digits, int n_half) {
    double m = (digits[0]-'0') / 100.0;
    double p = (digits[1]-'0') / 10.0;
    double t = ((digits[2]-'0')*10 + (digits[3]-'0')) / 100.0;
    bool symmetric = (m < 1e-9 || p < 1e-9);

    // cosine spacing – гуще у носика и хвостика
    std::vector<double> xc(n_half + 1);
    for (int i = 0; i <= n_half; ++i)
        xc[i] = 0.5 * (1.0 - std::cos(M_PI * i / n_half));

    auto thickness = [&](double x) {
        return 5*t*(0.2969*std::sqrt(x)
                  - 0.1260*x
                  - 0.3516*x*x
                  + 0.2843*x*x*x
                  - 0.1036*x*x*x*x);   // closed TE
    };

    auto camber = [&](double x) -> double {
        if (symmetric) return 0.0;
        return (x <= p)
            ? m/(p*p)*(2*p*x - x*x)
            : m/((1-p)*(1-p))*((1-2*p) + 2*p*x - x*x);
    };
    auto dcamber = [&](double x) -> double {
        if (symmetric) return 0.0;
        return (x <= p)
            ? 2*m/(p*p)*(p - x)
            : 2*m/((1-p)*(1-p))*(p - x);
    };

    std::vector<Vec2> upper(n_half+1), lower(n_half+1);
    for (int i = 0; i <= n_half; ++i) {
        double x  = xc[i];
        double yt = thickness(x);
        double yc = camber(x);
        double th = std::atan(dcamber(x));
        upper[i] = {(x - yt*std::sin(th)) * CHORD,
                    (yc + yt*std::cos(th)) * CHORD};
        lower[i] = {(x + yt*std::sin(th)) * CHORD,
                    (yc - yt*std::cos(th)) * CHORD};
    }

    // Угол атаки
    double alpha = ALPHA_DEG * M_PI / 180.0;
    auto rot = [&](Vec2 v) -> Vec2 {
        return { v.x*std::cos(alpha) + v.y*std::sin(alpha),
                -v.x*std::sin(alpha) + v.y*std::cos(alpha) };
    };

    // Контур: нижняя (TE→LE) + верхняя (LE→TE), без дублирования углов
    std::vector<Vec2> contour;
    contour.reserve(2*n_half);
    for (int i = n_half; i > 0; --i) contour.push_back(rot(lower[i]));
    for (int i = 0; i < n_half; ++i) contour.push_back(rot(upper[i]));
    return contour;
}

/*
 * Перерасположить точки равномерно по дуговой длине контура.
 */
static std::vector<Vec2> resample_contour(const std::vector<Vec2>& c, int n) {
    int nc = (int)c.size();
    std::vector<double> s(nc+1, 0.0);
    for (int i = 0; i < nc; ++i)
        s[i+1] = s[i] + (c[(i+1)%nc] - c[i]).norm();
    double L = s[nc];

    std::vector<Vec2> out(n);
    for (int k = 0; k < n; ++k) {
        double sk = L * k / n;
        // bisection
        int lo = 0, hi = nc-1;
        while (hi - lo > 1) {
            int mid = (lo+hi)/2;
            (s[mid] <= sk ? lo : hi) = mid;
        }
        double t = (sk - s[lo]) / (s[lo+1] - s[lo] + 1e-15);
        Vec2 a = c[lo], b = c[(lo+1)%nc];
        out[k] = {a.x + t*(b.x-a.x), a.y + t*(b.y-a.y)};
    }
    return out;
}

// ═══════════════════════════════════════════════════════════════════════
//  Геометрические утилиты
// ═══════════════════════════════════════════════════════════════════════

// Знак площади треугольника (CCW > 0)
static double signed_area2(Vec2 a, Vec2 b, Vec2 c) {
    return (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
}

static bool point_in_polygon(Vec2 p, const std::vector<Vec2>& poly) {
    int n = (int)poly.size();
    bool inside = false;
    for (int i = 0, j = n-1; i < n; j = i++) {
        double yi = poly[i].y, yj = poly[j].y;
        double xi = poly[i].x, xj = poly[j].x;
        if (((yi > p.y) != (yj > p.y)) &&
            (p.x < (xj-xi)*(p.y-yi)/(yj-yi) + xi))
            inside = !inside;
    }
    return inside;
}

// Ближайшая точка на отрезке [a,b] к точке p
static Vec2 closest_on_segment(Vec2 p, Vec2 a, Vec2 b) {
    Vec2 ab = b - a, ap = p - a;
    double t = ap.dot(ab) / (ab.norm2() + 1e-300);
    t = std::max(0.0, std::min(1.0, t));
    return {a.x + t*ab.x, a.y + t*ab.y};
}

// Расстояние от точки до полигона
static double dist_to_polygon(Vec2 p, const std::vector<Vec2>& poly) {
    int n = (int)poly.size();
    double d = std::numeric_limits<double>::max();
    for (int i = 0; i < n; ++i) {
        Vec2 cl = closest_on_segment(p, poly[i], poly[(i+1)%n]);
        d = std::min(d, (p - cl).norm());
    }
    return d;
}

//  Функция размера элемента  f(x) = h(x)/2
static double h_func(Vec2 p, const std::vector<Vec2>& airfoil) {
    double d = dist_to_polygon(p, airfoil);
    double t = std::max(0.0, std::min(1.0, d / D_BLEND));
    return H_WALL + (H_FAR - H_WALL) * t;
}

static double radius_func(Vec2 p, const std::vector<Vec2>& airfoil) {
    return h_func(p, airfoil) * 0.5;
}

//  Spatial hash для ускорения O(N) поиска соседей
struct SpatialHash {
    double cell_size;
    std::unordered_map<int64_t, std::vector<int>> grid;

    explicit SpatialHash(double cs) : cell_size(cs) {}

    int64_t key(int gx, int gy) const {
        return ((int64_t)(uint32_t)gx) | ((int64_t)(uint32_t)gy << 32);
    }
    void clear() { grid.clear(); }
    void insert(int idx, Vec2 p) {
        int gx = (int)std::floor(p.x / cell_size);
        int gy = (int)std::floor(p.y / cell_size);
        grid[key(gx,gy)].push_back(idx);
    }
    // Возвращает кандидатов в квадрате [gx-1..gx+1] × [gy-1..gy+1]
    void query(Vec2 p, std::vector<int>& out) const {
        int gx = (int)std::floor(p.x / cell_size);
        int gy = (int)std::floor(p.y / cell_size);
        for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy) {
                auto it = grid.find(key(gx+dx, gy+dy));
                if (it != grid.end())
                    for (int i : it->second) out.push_back(i);
            }
    }
};

static void sphere_packing(
    std::vector<Vec2>& pts_inner,
    const std::vector<Vec2>& pts_boundary,
    const std::vector<Vec2>& airfoil,
    std::array<double,4> box) {

    double x0=box[0], x1=box[1], y0=box[2], y1=box[3];
    int N_in  = (int)pts_inner.size();
    int N_bnd = (int)pts_boundary.size();
    int N     = N_in + N_bnd;

    // Объединяем внутренние и граничные узлы
    std::vector<Vec2> pts(N);
    for (int i = 0; i < N_in;  ++i) pts[i]       = pts_inner[i];
    for (int i = 0; i < N_bnd; ++i) pts[N_in+i]  = pts_boundary[i];

    std::vector<Vec2> force(N_in);   // силы только для внутренних узлов

    for (int iter = 0; iter < N_ITER; ++iter) {

        // Вычислить радиусы
        std::vector<double> r(N);
        for (int i = 0; i < N; i++) r[i] = radius_func(pts[i], airfoil);

        // Построить spatial hash (размер ячейки = avg(r)*2*R_NEIGH)
        double avg_r = 0;
        for (int i = 0; i < N_in; ++i) avg_r += r[i];
        avg_r /= N_in;
        double cell = avg_r * 2.0 * R_NEIGH;
        SpatialHash sh(cell);
        for (int i = 0; i < N; ++i) sh.insert(i, pts[i]);

        // Обнулить силы
        for (int i = 0; i < N_in; ++i) force[i] = {0,0};

        // Вычислить силы отталкивания
        double max_F = 0.0;
        std::vector<int> neighbors;
        neighbors.reserve(64);
        for (int i = 0; i < N_in; ++i) {
            neighbors.clear();
            sh.query(pts[i], neighbors);
            for (int j : neighbors) {
                if (j == i) continue;
                Vec2  d  = pts[i] - pts[j];
                double dist = d.norm();
                double d0   = r[i] + r[j];
                if (dist < d0 && dist > 1e-12) {
                    double f_mag = K_SPRING * (d0 - dist) / dist;
                    Vec2   f     = d * f_mag;
                    force[i]    += f;
                    // граничные точки фиксированы — не трогаем их
                }
            }
            double fn = force[i].norm();
            if (fn > max_F) max_F = fn;
        }

        // Обновить позиции внутренних точек
        double dt_cur = DT * std::pow(DT_DECAY, iter);
        for (int i = 0; i < N_in; ++i) {
            pts[i] += force[i] * dt_cur;

            // Проекция: прямоугольник
            pts[i].x = std::max(x0 + 1e-7, std::min(x1 - 1e-7, pts[i].x));
            pts[i].y = std::max(y0 + 1e-7, std::min(y1 - 1e-7, pts[i].y));

            // Проекция: если попала внутрь профиля -> вытолкнуть наружу
            if (point_in_polygon(pts[i], airfoil)) {
                // найти ближайший узел контура
                double best_d = std::numeric_limits<double>::max();
                int    best_k = 0;
                int    na = (int)airfoil.size();
                for (int k = 0; k < na; ++k) {
                    double dk = (pts[i] - airfoil[k]).norm();
                    if (dk < best_d) { best_d = dk; best_k = k; }
                }

                Vec2 ctr = airfoil[best_k];
                Vec2 dir = pts[i] - ctr;
                double dn = dir.norm();
                if (dn < 1e-12) dir = {0, 1e-3};
                else dir = dir * (1.0/dn);
                double push = r[i] * 0.6;
                pts[i] = ctr + dir * (best_d + push);
            }
        }

        if (max_F < EPS_CONV) {
            std::cout << "  Сходимость на итерации " << iter+1
                      << ", max|F| = " << max_F << "\n";
            break;
        }
    }

    // ── Laplacian smoothing ──
    std::cout << "  Laplacian smoothing (" << N_SMOOTH << " passes)...\n";
    {
        std::vector<double> r_sm(N);
        for (int i = 0; i < N; ++i) r_sm[i] = radius_func(pts[i], airfoil);
        double avg_r_sm = 0;
        for (int i = 0; i < N_in; ++i) avg_r_sm += r_sm[i];
        avg_r_sm /= N_in;
        double cell_sm = avg_r_sm * 3.0;
        SpatialHash sh_sm(cell_sm);
        for (int i = 0; i < N; ++i) sh_sm.insert(i, pts[i]);

        for (int pass = 0; pass < N_SMOOTH; ++pass) {
            std::vector<Vec2> new_pos(N_in);
            std::vector<int> nbrs;
            nbrs.reserve(32);
            for (int i = 0; i < N_in; ++i) {
                nbrs.clear();
                sh_sm.query(pts[i], nbrs);
                Vec2 sum = {0, 0};
                int  cnt = 0;
                double d0_i = r_sm[i] * 2.5;
                for (int j : nbrs) {
                    if (j == i) continue;
                    double dij = (pts[i] - pts[j]).norm();
                    if (dij < d0_i) { sum += pts[j]; ++cnt; }
                }
                if (cnt > 0) {
                    Vec2 centroid = sum * (1.0/cnt);
                    // мягкое смещение
                    new_pos[i] = pts[i] + (centroid - pts[i]) * 0.3;
                } else {
                    new_pos[i] = pts[i];
                }
            }
            for (int i = 0; i < N_in; ++i) {
                pts[i] = new_pos[i];
                // Проекция обратно
                pts[i].x = std::max(x0+1e-7, std::min(x1-1e-7, pts[i].x));
                pts[i].y = std::max(y0+1e-7, std::min(y1-1e-7, pts[i].y));
                if (point_in_polygon(pts[i], airfoil)) pts[i] = new_pos[i] * -1.0 + pts[i] * 2.0; // откат
            }
        }
    }

    // Вернуть внутренние точки
    for (int i = 0; i < N_in; ++i) pts_inner[i] = pts[i];
}

//  Триангуляция Делоне 
struct DTri {
    int v[3];               // вершины
    double cx, cy, r2;      // описанная окружность (центр, радиус²)
};

// Вычислить описанную окружность треугольника
static bool circumcircle(const std::vector<Vec2>& pts,
                         int a, int b, int c,
                         double& cx, double& cy, double& r2) {
    double ax = pts[a].x, ay = pts[a].y;
    double bx = pts[b].x, by = pts[b].y;
    double cx_ = pts[c].x, cy_ = pts[c].y;

    double D = 2*(ax*(by - cy_) + bx*(cy_ - ay) + cx_*(ay - by));
    if (std::abs(D) < 1e-12) return false;

    double ux = ((ax*ax+ay*ay)*(by-cy_) + (bx*bx+by*by)*(cy_-ay) + (cx_*cx_+cy_*cy_)*(ay-by)) / D;
    double uy = ((ax*ax+ay*ay)*(cx_-bx) + (bx*bx+by*by)*(ax-cx_) + (cx_*cx_+cy_*cy_)*(bx-ax)) / D;
    cx = ux; cy = uy;
    double dx = ax-ux, dy = ay-uy;
    r2 = dx*dx + dy*dy;
    return true;
}

static std::vector<Triangle> bowyer_watson(const std::vector<Vec2>& pts) {
    int N = (int)pts.size();

    // Супертреугольник — покрывает все точки
    double xmin = pts[0].x, xmax = pts[0].x;
    double ymin = pts[0].y, ymax = pts[0].y;
    for (auto& p : pts) {
        xmin = std::min(xmin, p.x); xmax = std::max(xmax, p.x);
        ymin = std::min(ymin, p.y); ymax = std::max(ymax, p.y);
    }
    double dx = xmax-xmin, dy = ymax-ymin;
    double d  = std::max(dx, dy);
    double mcx = (xmin+xmax)*0.5, mcy = (ymin+ymax)*0.5;

    // Вершины супертреугольника (добавляем в конец массива)
    std::vector<Vec2> all_pts(pts);
    all_pts.push_back({mcx - 2*d, mcy - d});     // N
    all_pts.push_back({mcx + 2*d, mcy - d});     // N+1
    all_pts.push_back({mcx,       mcy + 2*d});   // N+2

    std::vector<DTri> triangles;
    triangles.reserve(N * 4);

    // Начальный треугольник = супертреугольник
    {
        DTri st;
        st.v[0] = N; st.v[1] = N+1; st.v[2] = N+2;
        if (!circumcircle(all_pts, N, N+1, N+2, st.cx, st.cy, st.r2)) {
            throw std::runtime_error("Bowyer-Watson: bad supertriangle");
        }
        triangles.push_back(st);
    }

    std::vector<DTri> bad_tris;
    std::vector<std::pair<int,int>> poly_edges;
    // bad_tris.reserve(32);
    // poly_edges.reserve(64);

    for (int pi = 0; pi < N; ++pi) {
        double px = all_pts[pi].x, py = all_pts[pi].y;

        // Ищем плохие теругольники
        bad_tris.clear();
        for (auto& t : triangles) {
            double ddx = px - t.cx, ddy = py - t.cy;
            if (ddx*ddx + ddy*ddy < t.r2 * (1.0 + 1e-10)) {
                bad_tris.push_back(t);
            }
        }

        // Граница «полости» — рёбра, принадлежащие ровно одному плохому треугольнику
        poly_edges.clear();
        for (auto& bt : bad_tris) {
            for (int e = 0; e < 3; ++e) {
                int ea = bt.v[e], eb = bt.v[(e+1)%3];
                // Встречается ли это ребро ещё раз?
                bool shared = false;
                for (auto& bt2 : bad_tris) {
                    if (&bt2 == &bt) continue;
                    for (int e2 = 0; e2 < 3; ++e2) {
                        int ea2 = bt2.v[e2], eb2 = bt2.v[(e2+1)%3];
                        if ((ea==ea2 && eb==eb2) || (ea==eb2 && eb==ea2)) {
                            shared = true; break;
                        }
                    }
                    if (shared) break;
                }
                if (!shared) poly_edges.push_back({ea, eb});
            }
        }

        // Удалить плохие треугольники
        {
            // Перемещаем «хорошие» в начало
            auto new_end = std::remove_if(triangles.begin(), triangles.end(),
                [&](const DTri& t) {
                    for (auto& bt : bad_tris)
                        if (t.v[0]==bt.v[0] && t.v[1]==bt.v[1] && t.v[2]==bt.v[2])
                            return true;
                    return false;
                });
            triangles.erase(new_end, triangles.end());
        }

        // Соединить p с каждым ребром полости -> новые треугольники
        for (auto& [ea, eb] : poly_edges) {
            // Убедиться, что ориентация CCW
            if (signed_area2(all_pts[ea], all_pts[eb], all_pts[pi]) < 0)
                std::swap(ea, eb);
            DTri nt;
            nt.v[0] = ea; nt.v[1] = eb; nt.v[2] = pi;
            if (!circumcircle(all_pts, ea, eb, pi, nt.cx, nt.cy, nt.r2))
                continue;  // вырожденный — пропустить
            triangles.push_back(nt);
        }
    }

    // Удалить треугольники, касающиеся супертреугольника
    auto new_end = std::remove_if(triangles.begin(), triangles.end(),
        [&](const DTri& t) {
            return t.v[0]>=N || t.v[1]>=N || t.v[2]>=N;
        });
    triangles.erase(new_end, triangles.end());

    // Конвертировать в Triangle
    std::vector<Triangle> result;
    result.reserve(triangles.size());
    for (auto& t : triangles) result.push_back({t.v[0], t.v[1], t.v[2]});
    return result;
}

static std::vector<Triangle> filter_triangles(
    const std::vector<Triangle>& tris,
    const std::vector<Vec2>& pts,
    const std::vector<Vec2>& airfoil,
    std::array<double,4> box) {
    double x0=box[0], x1=box[1], y0=box[2], y1=box[3];
    std::vector<Triangle> out;
    out.reserve(tris.size());
    for (auto& t : tris) {
        double cx = (pts[t.v[0]].x + pts[t.v[1]].x + pts[t.v[2]].x) / 3.0;
        double cy = (pts[t.v[0]].y + pts[t.v[1]].y + pts[t.v[2]].y) / 3.0;
        if (cx < x0 || cx > x1 || cy < y0 || cy > y1) continue;
        if (point_in_polygon({cx,cy}, airfoil)) continue;
        out.push_back(t);
    }
    return out;
}

//  Запись MSH
static void write_msh(
    const std::string& filename,
    const std::vector<Vec2>& nodes,
    const std::vector<Triangle>& triangles,
    const std::vector<EdgeBC>& boundary_edges) {
    // Создать директорию (portable)
    {
        std::string dir = filename.substr(0, filename.find_last_of("/\\"));
        if (!dir.empty() && dir != filename) {
            std::string cmd = "mkdir -p \"" + dir + "\"";
            if (std::system(cmd.c_str()) != 0) {
                // Если mkdir не сработал — просто предупреждение
                std::cerr << "  Предупреждение: не удалось создать директорию: "
                          << dir << "\n";
            }
        }
    }

    std::ofstream f(filename);
    if (!f.is_open())
        throw std::runtime_error("write_msh: не могу открыть файл: " + filename);

    f << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";


    f << "$PhysicalNames\n4\n"
      << "1 10 \"inflow\"\n"
      << "1 11 \"outflow\"\n"
      << "1 12 \"wall\"\n"
      << "2 1 \"fluid\"\n"
      << "$EndPhysicalNames\n";

    // Узлы
    f << "$Nodes\n" << nodes.size() << "\n";
    f << std::scientific;
    f.precision(10);
    for (int i = 0; i < (int)nodes.size(); ++i)
        f << (i+1) << " " << nodes[i].x << " " << nodes[i].y << " 0\n";
    f << "$EndNodes\n";

    // Эелементы
    int n_edge = (int)boundary_edges.size();
    int n_tri  = (int)triangles.size();
    f << "$Elements\n" << (n_edge + n_tri) << "\n";

    int eid = 1;
    for (auto& e : boundary_edges) {
        // тип 1 = линия; 2 тега: физический, элементарный
        f << eid++ << " 1 2 " << e.tag << " " << e.tag
          << " " << (e.v0+1) << " " << (e.v1+1) << "\n";
    }
    for (auto& t : triangles) {
        // тип 2 = треугольник
        f << eid++ << " 2 2 1 1"
          << " " << (t.v[0]+1)
          << " " << (t.v[1]+1)
          << " " << (t.v[2]+1) << "\n";
    }
    f << "$EndElements\n";
    f.close();

    std::cout << "  Записан: " << filename << "\n";
            //   << "  Узлов: " << nodes.size()
            //   << "  Гр.рёбер: " << n_edge
            //   << "  Ячеек: " << n_tri << "\n";
}

// Граничные ребра
static std::vector<EdgeBC> build_boundary_edges(
    int n_box,     // количество узлов прямоугольника
    int n_af,      // количество узлов профиля
    int n_side,    // N_BOX_SIDE
    int offset_box,
    int offset_af) {
    std::vector<EdgeBC> edges;

    int s = n_side - 1;

    // left (inflow, tag=10)
    for (int k = 0; k < s; ++k)
        edges.push_back({offset_box + k, offset_box + k+1, 10});

    // top (wall, tag=12)
    for (int k = 0; k < s; ++k)
        edges.push_back({offset_box + s+k, offset_box + s+k+1, 12});

    // right (outflow, tag=11)
    for (int k = 0; k < s; ++k)
        edges.push_back({offset_box + 2*s+k, offset_box + 2*s+k+1, 11});

    // bottom (wall, tag=12) — последнее ребро замкнуто на 0
    for (int k = 0; k < s-1; ++k)
        edges.push_back({offset_box + 3*s+k, offset_box + 3*s+k+1, 12});
    edges.push_back({offset_box + n_box-1, offset_box + 0, 12});

    // Профиль (wall, tag=12)
    for (int k = 0; k < n_af; ++k)
        edges.push_back({offset_af + k, offset_af + (k+1)%n_af, 12});

    return edges;
}

//  Построение узлов прямоугольной границы
static std::vector<Vec2> make_box_boundary(std::array<double,4> box, int n_side) {
    double x0=box[0], x1=box[1], y0=box[2], y1=box[3];
    std::vector<Vec2> pts;
    pts.reserve(4*(n_side-1));

    // left: (x0, y0→y1)
    for (int k = 0; k < n_side-1; ++k)
        pts.push_back({x0, y0 + (y1-y0)*k/(n_side-1)});
    // top: (x0→x1, y1)
    for (int k = 0; k < n_side-1; ++k)
        pts.push_back({x0 + (x1-x0)*k/(n_side-1), y1});
    // right: (x1, y1→y0)
    for (int k = 0; k < n_side-1; ++k)
        pts.push_back({x1, y1 - (y1-y0)*k/(n_side-1)});
    // bottom: (x1→x0, y0)
    for (int k = 0; k < n_side-1; ++k)
        pts.push_back({x1 - (x1-x0)*k/(n_side-1), y0});

    return pts;
}


//  Главная функция генерации сетки
static void build_airfoil_mesh(const std::string& output_path) {

    // 1. Профиль
    auto raw_contour = make_naca4(NACA_DIGITS, N_AIRFOIL/2);
    auto airfoil = resample_contour(raw_contour, N_AIRFOIL);

    // 2. Расчётная область 
    std::array<double,4> box = {-LX_LEFT, CHORD+LX_RIGHT, -LY, LY};

    // 3. Граничные узлы прямоугольника
    auto box_pts = make_box_boundary(box, N_BOX_SIDE);

    // 4. Начальные внутренние точки (случайные)
    std::mt19937_64 rng(42);
    auto uniform = [&](double lo, double hi) {
        return lo + (hi-lo)*((double)rng() / (double)std::mt19937_64::max());
    };

    std::vector<Vec2> inner;
    inner.reserve(N_INNER);
    int attempts = 0;
    while ((int)inner.size() < N_INNER && attempts < N_INNER*20) {
        ++attempts;
        Vec2 p = {uniform(box[0]+0.01, box[1]-0.01),
                  uniform(box[2]+0.01, box[3]-0.01)};
        if (!point_in_polygon(p, airfoil))
            inner.push_back(p);
    }

    // 5. Метод упаковки сфер
    // Объединим граничные точки для передачи в упаковщик
    std::vector<Vec2> bnd_all;
    bnd_all.insert(bnd_all.end(), box_pts.begin(),  box_pts.end());
    bnd_all.insert(bnd_all.end(), airfoil.begin(), airfoil.end());

    sphere_packing(inner, bnd_all, airfoil, box);

    // 6. Объединение всех узлов
    // Порядок: box - airfoil - inner
    int n_box = (int)box_pts.size();
    int n_af  = (int)airfoil.size();
    int n_in  = (int)inner.size();

    std::vector<Vec2> all_pts;
    all_pts.reserve(n_box + n_af + n_in);
    all_pts.insert(all_pts.end(), box_pts.begin(), box_pts.end());
    all_pts.insert(all_pts.end(), airfoil.begin(), airfoil.end());
    all_pts.insert(all_pts.end(), inner.begin(),   inner.end());

    // 7. Триангуляция Делоне
    auto raw_tris = bowyer_watson(all_pts);

    // 8. Фильтрация
    auto triangles = filter_triangles(raw_tris, all_pts, airfoil, box);

    // 9. Граничные рёбра
    auto boundary_edges = build_boundary_edges(
        n_box, n_af, N_BOX_SIDE,
        0,      // offset_box
        n_box   // offset_af
    );

    // 10. Запись .msh
    write_msh(output_path, all_pts, triangles, boundary_edges);

}

int main(int argc, char* argv[])
{
    std::string output = "../Meshes/airfoil.msh";
    if (argc > 1) output = argv[1];

    try {
        build_airfoil_mesh(output);
    } catch (const std::exception& e) {
        std::cerr << "ОШИБКА: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
