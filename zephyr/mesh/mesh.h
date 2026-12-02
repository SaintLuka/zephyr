#pragma once

#include <zephyr/configuration.h>

#include <zephyr/utils/threads.h>
#include <zephyr/utils/mpi.h>

#include <zephyr/mesh/node.h>
#include <zephyr/mesh/cell.h>
#include <zephyr/mesh/raw/distributor.h>
#include <zephyr/mesh/raw/tourism.h>
#include <zephyr/mesh/raw/migration.h>
#include <zephyr/mesh/decomp/ORB.h>

#include "zephyr/geom/generator/array2d.h"

// forward declaration
namespace zephyr::geom {
class Line;
class Polygon;
class Polyhedron;
class Generator;

namespace cgrid {
class Grid;
}
}

namespace zephyr::mesh {

/// @brief Эйлерова сетка.
/// @ingroup raw-mesh
///
/// Поддерживается три типа сеток:
///   1. Двумерная AMR сетка, по 8 граней, по 9 вершин на ячейку.
///   2. Трехмерная AMR сетка, по 24 грани, по 27 вершин на ячейку.
///   3. Неструктурированная/произвольная сетка. Произвольное число граней
///      и вершин на ячейку, но вершины не уникальны.
class Mesh {
    if_mpi(using mpi = utils::mpi;)
    using threads = utils::threads;
    using ORB = decomp::ORB;
    using Decomposition = decomp::Decomposition;

public:
    /// @{ @name Создание сетки

    /// @brief Инициализация сетки из json-конфига
    explicit Mesh(const utils::Json& config);

    /// @brief Создание сетки с помощью сеточного генератора
    explicit Mesh(geom::Generator& gen, bool unique_nodes = false);

    explicit Mesh(geom::Grid&& grid, bool unique_nodes = false);

    /// @brief Сетка для заполнения ячейками через push_back;
    /// Можно добавлять полигоны и многогранники, но связи с соседями
    /// не восстанавливаются, используется для визуализации.
    static Mesh PolySet(int dim);

    /// @brief Добавить на неструктурированную сетку ячейку в виде отрезка
    /// (сплюснутая четырехугольная ячейка)
    void push_back(const geom::Line& line);

    /// @brief Добавить на неструктурированную сетку ячейку в виде
    /// произвольного многоугольника
    void push_back(const geom::Polygon& poly);

    /// @brief Добавить на неструктурированную сетку ячейку в виде
    /// произвольного многогранника
    void push_back(const geom::Polyhedron& poly);

    /// @brief Добавить треугольный маркер (ячейка)
    void add_marker(const geom::Vector3d& pos, double size);

    /// @}

    /// @{ @name Общие свойства

    /// @brief Размерность сетки (= 2 для сеток с осевой симметрией)
    int dim() const { return local_cells_.dim(); }

    /// @brief Сетка с осевой симметрией?
    bool axial() const { return local_cells_.axial(); }

    /// @brief Отсутствуют ячейки на данном процессе?
    bool empty() const { return n_cells() == 0; }

    /// @brief Число ячеек на данном процессе
    index_t n_cells() const { return local_cells_.n_cells(); }

    /// @brief Ограничивающий прямоугольник (кубоид) области
    geom::Box bbox() const;

    /// @}

    /// @{ @name Массивы данных

    /// @brief Сетка хранит тип T с именем name?
    template <typename T>
    bool contain_field(const std::string& name) const {
        return local_cells_.data.contain<T>(name);
    }

    /// @brief Извлечь поле с именем name для типа T
    template <typename T>
    Storable<T> find_field(const std::string& name) const {
        return local_cells_.data.find<T>(name);
    }

    /// @brief Добавить данные к ячейкам сетки
    /// @param name Имя массива данных
    template <typename T>
    Storable<T> add(const std::string& name) {
        return add_cell_data<T>(name);
    }

    /// @brief Добавить данные к ячейкам сетки
    /// @param name Имя массива данных
    template <typename T>
    Storable<T> add_cell_data(const std::string& name);

    /// @brief Добавить данные к узлам сетки
    /// @param name Имя массива данных
    template <typename T>
    Storable<T> add_node_data(const std::string& name);

    /// @brief Добавить векторный тип данных к ячейкам сетки
    /// @param name Имя поля данных должно быть уникальным
    /// @param count Число компонент
    template<typename T>
    Storable<T> add(const std::string &name, int count) {
        return add_cell_data<T>(name, count);
    }

    /// @brief Добавить векторный тип данных к ячейкам сетки
    /// @param name Имя поля данных должно быть уникальным
    /// @param count Число компонент
    template<typename T>
    Storable<T> add_cell_data(const std::string &name, int count);

    /// @brief Добавить векторный тип данных к узлам сетки
    /// @param name Имя поля данных должно быть уникальным
    /// @param count Число компонент
    template<typename T>
    Storable<T> add_node_data(const std::string &name, int count);

    /// @brief Добавить несколько одинаковых **скалярных** полей
    /// @param names Имена полей данных, должны быть уникальными
    /// @tparam Names Произвольное число аргументов (> 1), которые можно
    /// конвертировать в `std::string`, для всех выполнится `add<T>`.
    /// @return Кортеж из `Storable<T>` для нескольких аргументов (для structure binding).
    template<typename T, typename... Names, typename = std::enable_if_t<
            (sizeof...(Names) > 1) && (std::is_convertible_v<Names, std::string> && ...)>>
    auto add_multi(Names&&... names) {
        // Короче жесть, тут сложно было добиться соблюдения порядка
        // с круглыми скобками std::tuple() или std::make_tuple() не работают.
        return std::tuple{add<T>(std::string(std::forward<Names>(names)))...};
    }

    /// @brief Удалить последнее (!) поле данных ячеек
    template <typename T>
    void pop(Storable<T> type) {
        return pop_cell_data<T>(type);
    }

    /// @brief Удалить последнее (!) поле данных ячеек
    template <typename T>
    void pop_cell_data(Storable<T> type);

    /// @brief Поменять местами два массива данных
    template <typename T>
    void swap(Storable<T> var1, Storable<T> var2);

    /// @}

    /// @{ @name Выбор ячеек

    /// @brief Итератор, указывающий на первую ячейку
    Cell_Iter begin();

    /// @brief Итератор, указывающий на ячейку за последней
    Cell_Iter end();

    /// @brief Локальная ячейка по индексу
    Cell operator[](index_t idx);

    /// @}

    /// @{ @name Многопоточное выполнение функций

    /// @brief Выполнить функцию для всех ячеек сетки
    template<int n_tasks_per_thread = utils::default_n_tasks_per_thread, class Func, class... Args>
    void for_each(Func &&func, Args&&... args) {
        threads::for_each<n_tasks_per_thread>(begin(), end(),
                std::forward<Func>(func), std::forward<Args>(args)...);
    }

    /// @brief Параллельно по тредам посчитать минимум
    template<int n_tasks_per_thread = utils::default_n_tasks_per_thread, typename Value, class Func>
    Value min(Func &&func, const Value &init) {
        return threads::min<n_tasks_per_thread>(begin(), end(), init, std::forward<Func>(func));
    }

    /// @brief Параллельно по тредам посчитать минимум
    template<int n_tasks_per_thread = utils::default_n_tasks_per_thread, class Func>
    auto min(Func &&func) {
        return threads::min<n_tasks_per_thread>(begin(), end(), std::forward<Func>(func));
    }

    /// @brief Параллельно по тредам посчитать максимум
    template<int n_tasks_per_thread = utils::default_n_tasks_per_thread, typename Value, class Func>
    Value max(Func &&func, const Value &init) {
        return threads::max<n_tasks_per_thread>(begin(), end(), init, std::forward<Func>(func));
    }

    /// @brief Параллельно по тредам посчитать максимум
    template<int n_tasks_per_thread = utils::default_n_tasks_per_thread, class Func>
    auto max(Func &&func) {
        return threads::max<n_tasks_per_thread>(begin(), end(), std::forward<Func>(func));
    }

    /// @brief Параллельно по тредам посчитать сумму
    template<int n_tasks_per_thread = utils::default_n_tasks_per_thread, class Func, typename Value>
    auto sum(Func &&func, const Value& init) {
        return threads::sum<n_tasks_per_thread>(begin(), end(), init, std::forward<Func>(func));
    }

    /// @}

    /// @{ @name Адаптация сетки

    /// @brief Сетка считается адаптивной, если она состоит из AMR-ячеек
    /// и выставлен максимальный уровень адаптации больше нуля.
    bool adaptive() const;

    /// @brief Максимальный уровень адаптации сетки
    int max_level() const;

    /// @brief Установить допустимый уровень адаптации (>= 0).
    /// Не сработает для сеток общего вида без возможности адаптации.
    void set_max_level(int max_level);

    /// @brief Установить распределитель данных при адаптации,
    /// допустимые значения: "empty", "simple".
    void set_distributor(const std::string& name);

    /// @brief Установить распределитель данных при адаптации
    void set_distributor(Distributor distr);

    /// @brief Найти ячейки на адаптацию (с флагом 1), поставить флаг
    /// на адаптацию также у их соседей через грань.
    /// @param count Сколько раз проделать операцию? За одну операцию флаг
    /// распространяется к соседям через грань.
    void make_shuba(int count);

    /// @brief Выполнить адаптацию сетки
    void refine();

    /// @brief Адаптировать сетку целиком до некоторого уровня
    /// По умолчанию до максимального уровня адаптации.
    void refine_full(int level = -1);

    /// @brief Уменьшить буферы памяти
    void shrink();

    /// @brief Поправить референсную сетку
    void check_reference(bool fix = false);

    /// @}

    /// @{ @name Части распределенной сетки

    /// @brief Неявное преобразование в RawCells
    operator RawCells&() { return locals(); }

    /// @brief Локальные ячейки (принадлежат данному процессу)
    RawCells& locals() { return local_cells_; }

    /// @brief Локальные ячейки (принадлежат данному процессу)
    RawCells& local_cells() { return local_cells_; }

    /// @brief Локальные ячейки (принадлежат данному процессу)
    const RawCells& locals() const { return local_cells_; }

    /// @brief Локальные ячейки (принадлежат данному процессу)
    const RawCells& local_cells() const { return local_cells_; }

#ifdef ZEPHYR_MPI
    /// @brief Слой обменных ячеек (с других процессов)
    RawCells& ghosts() { return tourists_.ghost_cells(); }

    /// @brief Слой обменных ячеек (с других процессов)
    const RawCells& ghosts() const { return tourists_.ghost_cells(); }
#endif

    /// @}

    /// @{ @name Работа с распределенной сеткой

    /// @brief Обмен данными между процессами, в массивы ghosts пересылаются
    /// данные с других процессов. Последовательное выполнение send и recv.
    /// @param vars Положительное количество параметров типа Storable<T>, для
    /// которых осуществляется обмен.
    template <typename... Args, typename = std::enable_if_t<(sizeof...(Args) > 0)> >
    void sync(Args&&... vars) {
        sync_cells(std::forward<Args>(vars)...);
    }

    template <typename... Args, typename = std::enable_if_t<(sizeof...(Args) > 0)> >
    void sync_cells(Args&&... vars);

    template <typename... Args, typename = std::enable_if_t<(sizeof...(Args) > 0)> >
    void sync_nodes(Args&&... vars);

    /// @brief Ссылка на декомпозицию
    const Decomposition& decomp() const { return *decomp_; }

    /// @brief Добавить декомпозицию сетки, основная функция
    /// @param decmp Умный указатель на декомпозицию
    /// @param update Сразу перераспределить ячейки
    void set_decomposition(Decomposition::Ref decmp, bool update=true);

    /// @brief Добавить ORB декомпозицию сетки
    /// @param orb Ссылка на ORB декомпозицию, внутри функции заменяется
    /// @param update Сразу перераспределить ячейки
    void set_decomposition(ORB& orb, bool update=true);

    /// @brief Добавить ORB декомпозицию сетки, используется простейший
    /// конструктор ORB декомпозиции.
    /// @param type Тип ORB декомпозиции
    /// @param update Сразу перераспределить ячейки
    void set_decomposition(const std::string& type, bool update=true);

    /// @brief Балансирует нагрузку по числу ячеек
    void balancing();

    /// @brief Балансирует нагрузку по полученной нагрузке
    void balancing(double load);

    /// @brief Предбалансировка по числу ячеек
    /// @param n_iters Количество итераций балансировки
    void prebalancing(int n_iters);

    /// @brief Перераспределить ячейки между процессами в соответствии с
    /// рангом, который возвращает функция decomp_::rank().
    ///
    /// До вызова redistribute распределенная сетка должна быть согласована
    /// и после вызова остается согласованной (массивы locals и ghosts
    /// корректно связаны). В качестве аргументов передаются параметры,
    /// которые необходимо сохранить и перенести при декомпозиции.
    template <typename... Args>
    void redistribute(Args&&... vars);

    /// @}

    /// @{ @name Функции структурированной сетки

    /// @brief Структурированная сетка (распределенная = false)
    bool structured() const { return structured_; }

    /// @brief Число ячеек по оси x для структурированных сеток,
    /// число всех ячеек для сеток общего вида
    int nx() const { return nx_; };

    /// @brief Число ячеек по оси y для структурированных сеток,
    /// единица для сеток общего вида
    int ny() const { return ny_; };

    /// @brief Число ячеек по оси z для структурированных сеток,
    /// единица для сеток общего вида
    int nz() const { return nz_; };

    /// @brief Получить ячейку по нескольким индексам подразумевая, что сетка
    /// является структурированной. Индексы периодически замкнуты (допускаются
    /// отрицательные индексы и индексы сверх нормы)
    /// @details Не актуально для распределенных сеток
    Cell operator()(index_t i, index_t j);

    /// @brief Получить ячейку по нескольким индексам подразумевая, что сетка
    /// является структурированной. Индексы периодически замкнуты (допускаются
    /// отрицательные индексы и индексы сверх нормы)
    /// @details Не актуально для распределенных сеток
    Cell operator()(index_t i, index_t j, index_t k);

    /// @}

    /// @{ @name Работа с уникальными узлами
    ///
    /// @brief Заполнен ли массив с уникальными узлами?
    bool has_nodes() const { return !local_nodes_.empty(); }

    /// @brief Ссылка на массив уникальных узлов
    NodesRange nodes() ;

    /// @brief Ссылка на массив уникальных узлов
    RawNodes& local_nodes() { return local_nodes_; }

    /// @brief Ссылка на массив уникальных узлов
    const RawNodes& local_nodes() const { return local_nodes_; }

    /// @brief Ссылка на массив уникальных узлов
    RawNodes& ghost_nodes();

    /// @brief Ссылка на массив уникальных узлов
    const RawNodes& ghost_nodes() const;

    /// @}

    /// @{ @name debug functions

    /// @brief Статистика по использованию памяти
    void memory_usage() const;

    /// @brief Проверить базовую сетку
    int check_base() const;

    /// @brief Проверить сетку после адаптации
    int check_refined() const;

    /// @brief Полностью сохранить сетку
    /// @param sroot Корневая директория для сохранения
    /// @param variables Переменные для сохранения
    void backup(const std::string& sroot, const std::vector<std::string>& variables) const;

    /// @}

private:
    /// @brief Конструктор пустой сетки
    Mesh() = default;

    /// @brief Реальный конструктор сетки
    void build_(geom::Generator& gen, bool unique_nodes);

    /// @brief Синхронизовать общие параметры сетки
    void sync_params_();

    /// @brief Инициализация параметров AMR-ячеек
    void init_amr();

    /// @brief Балансировка флагов адаптации
    void balance_flags();

    /// @brief Применение флагов адаптации (после балансировки)
    void apply_flags();

    /// @brief Выставить новые ранги ячеек по декомпозиции
    void setup_ranks();

    /// @brief Максимальный уровень адаптации для адаптивной сетки
    int max_level_ = 0;

    /// @brief Процедуры слияния и огрубления данных при адаптации
    Distributor distributor_;

    RawCells local_cells_;  ///< Ячейки, которые принадлежат данному процессу
    RawNodes local_nodes_;  ///< Узлы, которые принадлежат данному процессу

    /// @brief Метод декомпозиции
    Decomposition::Ptr decomp_ = nullptr;

#ifdef ZEPHYR_MPI
    Tourism   tourists_;  ///< Построение обменных слоев и обмены
    Migration migrants_;  ///< Пересылка ячеек при изменении декомпозиции
#endif

    /// @brief Структурированная сетка? (только для однопроцессорных)
    bool structured_{false};
    int nx_{1}, ny_{1}, nz_{1};  ///< Размеры структурированной сетки
};


// ============================================================================
//                    Реализации шаблонных функций
// ============================================================================

template <typename T>
Storable<T> Mesh::add_cell_data(const std::string& name) {
    auto res1 = local_cells_.data.add<T>(name);
#ifdef ZEPHYR_MPI
    auto res2 = tourists_.add_cell_data<T>(name);
    if (res1 != res2) {
        throw std::runtime_error("Mesh error: bad add_cell_data<T> #2");
    }
#endif
    return res1;
}

template <typename T>
Storable<T> Mesh::add_node_data(const std::string& name) {
    auto res1 = local_nodes_.data.add<T>(name);
#ifdef ZEPHYR_MPI
    auto res2 = tourists_.add_node_data<T>(name);
    if (res1 != res2) {
        throw std::runtime_error("Mesh error: bad add_node_data<T> #2");
    }
#endif
    return res1;
}

template <typename T>
Storable<T> Mesh::add_cell_data(const std::string& name, int count) {
    auto res1 = local_cells_.data.add<T>(name, count);
#ifdef ZEPHYR_MPI
    auto res2 = tourists_.add_cell_data<T>(name, count);
    if (res1 != res2) {
        throw std::runtime_error("Mesh error: bad add_cell_data<T> #2");
    }
#endif
    return res1;
}

template <typename T>
void Mesh::pop_cell_data(Storable<T> type) {
    local_cells_.data.pop(type);
#ifdef ZEPHYR_MPI
    tourists_.pop_cell_data(type);
#endif
}

template <typename T>
Storable<T> Mesh::add_node_data(const std::string& name, int count) {
    auto res1 = local_nodes_.data.add<T>(name, count);
#ifdef ZEPHYR_MPI
    auto res2 = tourists_.add_node_data<T>(name, count);
    if (res1 != res2) {
        throw std::runtime_error("Mesh error: bad add_node_data<T> #2");
    }
#endif
    return res1;
}

template <typename T>
void Mesh::swap(Storable<T> var1, Storable<T> var2) {
    local_cells_.data.swap<T>(var1, var2);
#ifdef ZEPHYR_MPI
    tourists_.swap_cell_data<T>(var1, var2);
#endif
}

template <typename... Args, typename >
void Mesh::sync_cells(Args&&... vars) {
#ifdef ZEPHYR_MPI
    if (mpi::single()) return;
    tourists_.sync(local_cells_, std::forward<Args>(vars)...);
#endif
}

template <typename... Args, typename >
void Mesh::sync_nodes(Args&&... vars) {
#ifdef ZEPHYR_MPI
    if (mpi::single()) return;
    tourists_.sync(local_nodes_, std::forward<Args>(vars)...);
#endif
}

template <typename... Args>
void Mesh::redistribute(Args&&... vars) {
#ifdef ZEPHYR_MPI
    if (mpi::single()) return;

    setup_ranks();
    migrants_.migrate(
        tourists_, local_cells_, local_nodes_,
        std::forward<Args>(vars)...);
#endif
}

} // namespace zephyr::mesh