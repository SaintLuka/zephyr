#pragma once

#include <algorithm>
#include <array>
#include <vector>
#include <string>
#include <tuple>
#include <span>
#include <type_traits>

#include <zephyr/utils/buffer.h>
#include <zephyr/mesh/memory.h>

namespace zephyr::mesh {

/// @brief Структура для доступа к полям Storage
template<typename T>
class Storable {
public:
    using type = T; ///< Хранимый тип

    Storable() = default;

    operator bool() const { return index >= 0; }

    bool operator!=(Storable<T> other) const { return index != other.index; }

    bool operator==(Storable<T> other) const { return index == other.index; }

    /// @brief MPI-тэг, используется в пересылках
    int tag() const { return 123000 + index; }

    /// @brief Число компонент
    constexpr int size() const { return 1; }

private:
    /// @brief Только Storage может создавать
    friend class Storage;

    /// @brief Создать из целочисленного типа, может только Storage
    template <std::integral V>
    explicit Storable(V index) : index(static_cast<int>(index)) { }

    /// @brief Смещение в массиве структур
    int index = -1;
};

/// @brief Структура для доступа к полям Storage
/// (специализация для статических массивов)
template <typename T, std::size_t N>
class Storable<T[N]> {
public:
    using type = T; ///< Хранимый тип

    Storable() = default;

    operator bool() const { return index >= 0; }

    bool operator!=(Storable<T[N]> other) const { return index != other.index; }

    bool operator==(Storable<T[N]> other) const { return index == other.index; }

    /// @brief MPI-тэг, используется в пересылках
    int tag() const { return 123000 + index; }

    /// @brief Число компонент
    constexpr int size() { return static_cast<int>(N); }

private:
    /// @brief Только Storage может создавать
    friend class Storage;

    /// @brief Создать из целочисленного типа, может только Storage
    template <std::integral V>
    explicit Storable(V index) : index(static_cast<int>(index)) { }

    /// @brief Смещение в массиве структур
    int index = -1;
};

/// @brief Структура для доступа к полям Storage
/// (специализация для статических массивов)
template <typename T>
class Storable<T[]> {
public:
    using type = T; ///< Хранимый тип

    Storable() = default;

    operator bool() const { return index >= 0; }

    bool operator!=(Storable<T[]> other) const { return index != other.index; }

    bool operator==(Storable<T[]> other) const { return index == other.index; }

    /// @brief MPI-тэг, используется в пересылках
    int tag() const { return 123000 + index; }

    /// @brief Число компонент
    constexpr int size() const { return size_; }

private:
    /// @brief Только Storage может создавать
    friend class Storage;

    /// @brief Создать из целочисленного типа, может только Storage
    template <std::integral V>
    explicit Storable(V index, int size) : index(static_cast<int>(index)), size_(size) { }

    /// @brief Смещение в массиве структур
    int index = -1;
    int size_ = -1;
};

namespace soa {

template<typename>
struct is_storable_one : std::false_type { };

template<typename T>
struct is_storable_one<Storable<T>> : std::true_type { };

/// @brief Все типы в parameter pack являются `Storable<T>`
template<typename... Args>
constexpr bool is_storable() {
    return (is_storable_one<std::decay_t<Args>>::value && ...);
}

/// @brief Статическая проверка, что все типы в паке являются Storable<T>
template<typename... Args>
constexpr void assert_storable() {
    static_assert(is_storable<Args...>(), "All types must be storable");
}

} // namespace soa

/// @brief Класс для хранения данных в форме SoA (Structure of Arrays).
///
/// Для каждой переменной хранит имя и байтовый буфер, внутри буферов также
/// есть информация о размере элементов и MPI-тип для пересылок.
class Storage final {
    using Buffer = utils::Buffer;

public:
    /// @brief Пустое хранилище заданного размера
    explicit Storage(size_t size = 0) : m_size(size) { }

    /// @brief Создать пустое хранилище с такими же массивами данных
    Storage same() const;

    /// @brief Размер массивов данных равен нулю? (даже если данных нет)
    bool empty() const { return m_size == 0; }

    /// @brief Получить размер массивов данных (даже если данных нет)
    size_t size() const { return m_size; }

    /// @brief Изменить размер массивов данных (даже если данных нет)
    void resize(size_t new_size);

    /// @brief Изменить размер массивов данных (даже если данных нет)
    void reserve(size_t new_size);

    /// @brief Изменить размеры буферов под размеры данных
    void shrink_to_fit();

    /// @brief Использование памяти
    memory_t memory_usage() const;

    /// @brief Содержит поле с именем name?
    bool contain(const std::string &name) const;

    /// @brief Содержит и поддерживает тип?
    template <typename T>
    bool contain(const std::string &name) const;

    /// @brief Найти поле с именем name для типа T.
    /// Возвращает невалидный Storable<T>, если поле не найдено.
    /// @throw runtime_error, если поле с таким именем найдено,
    /// но оно не поддерживает тип T.
    template <typename T>
    Storable<T> find(const std::string &name) const;

    /// @brief Извлечь поле с именем name для типа T.
    /// Возвращает невалидный Storable<T>, если поле не найдено.
    /// @throw runtime_error, если поле с таким именем найдено,
    /// но оно не поддерживает тип T или не совпадает count.
    template <typename T>
    Storable<T> find(const std::string &name, int count) const;

    /// @brief Добавить поле данных. Если поле данных с таким именем и типом
    /// уже существует, то возвращается его ключ.
    /// @param name Имя поля данных
    /// @code
    ///     Storable<int> a = s.add<int>("a");       // скалярный тип
    ///     Storable<int[4]> b = s.add<int[4]>("b"); // статический векторный тип
    /// @endcode
    template <typename T>
    Storable<T> add(const std::string &name);

    /// @brief Добавить векторное поле данных. Если поле данных с таким именем,
    /// типом и числом компонент уже существует, то возвращается его ключ.
    /// @param name Имя поля данных
    /// @param count Число компонент
    /// @code
    ///     Storable<int[]> a = s.add<int[]>("a", 4); // векторный тип
    /// @endcode
    template <typename T>
    Storable<T> add(const std::string &name, int count);

    /// @brief Добавить несколько одинаковых **скалярных** полей
    /// @param names Имена полей данных, должны быть уникальными
    /// @tparam Names Произвольное число аргументов (> 1), которые можно
    /// конвертировать в `std::string`, для всех выполнится `add<T>`.
    /// @return Кортеж из `Storable<T>` для нескольких аргументов (для structure binding).
    template<typename T, typename... Names, typename = std::enable_if_t<
            (sizeof...(Names) > 1) && (std::is_convertible_v<Names, std::string> && ...)>>
    auto add_multi(Names&&... names) {
        static_assert(utils::is_simple_type_v<T>, "T must be simple type");
        // Тут сложно было добиться соблюдения порядка, варианты
        // с круглыми скобками std::tuple() или std::make_tuple() не работают.
        return std::tuple{add<T>(std::string(std::forward<Names>(names)))...};
    }

    /// @brief Удалить последнее (!) поле данных
    template <typename T>
    void pop(Storable<T> type);

    /// @brief Значение или span (предполагается единственный массив)
    template <typename T>
    T& get_val(size_t idx) { return m_data[0].get_val<T>(idx); }

    /// @brief Значение или span (предполагается единственный массив)
    template <typename T>
    const T& get_val(size_t idx) const { return m_data[0].get_val<T>(idx); }


    /// @brief Получить ссылку на значение
    template <typename T>
    T& get_val(Storable<T> var, size_t idx) {
        return m_data[var.index].template get_val<T>(idx);
    }

    /// @brief Получить ссылку на значение
    template <typename T>
    std::span<T> get_val(Storable<T[]> var, size_t idx) {
        return m_data[var.index].template get_val<T[]>(idx);
    }

    /// @brief Получить ссылку на значение
    template <typename T, size_t N>
    std::span<T, N> get_val(Storable<T[N]> var, size_t idx) {
        return m_data[var.index].template get_val<T[N]>(idx);
    }

    /// @brief Получить константную ссылку на значение
    template <typename T>
    const T& get_val(Storable<T> var, size_t idx) const {
        return m_data[var.index].template get_val<T>(idx);
    }

    /// @brief Получить константную ссылку на значение
    template <typename T>
    std::span<const T> get_val(Storable<T[]> var, size_t idx) const {
        return m_data[var.index].template get_val<T[]>(idx);
    }

    /// @brief Получить константную ссылку на значение
    template <typename T, size_t N>
    std::span<const T, N> get_val(Storable<T[N]> var, size_t idx) const {
        return m_data[var.index].template get_val<T[N]>(idx);
    }

    /// @brief Получить буфер, соответствующий `Storable<T>`
    template<typename T>
    Buffer& operator[](Storable<T> var) { return m_data[var.index]; }

    /// @brief Получить буфер, соответствующий `Storable<T>`
    template<typename T>
    const Buffer& operator[](Storable<T> var) const { return m_data[var.index]; }

    /// @brief Получить ссылку на буфер по имени. Кидает исключение (!),
    /// если буфера с таким именем нет
    const Buffer& operator[](const std::string& name) const;

    /// @brief Получить массив указателей на данные (может быть пустым)
    /// @tparam Args Произвольное число аргументов, каждый из которых имеет
    /// тип `Storable<T>`
    template<typename... Args>
    std::array<Buffer*, sizeof...(Args)>
    operator[](const std::tuple<Args...>& vars) {
        soa::assert_storable<Args...>();
        return std::apply([this](const auto&... args) {
            return std::array<Buffer*, sizeof...(Args)>{(m_data.data() + args.index)...};
        }, vars);
    }

    /// @brief Скопировать данные с индекса from на индекс to
    void copy_data(size_t from, size_t to);

    /// @brief Скопировать все данные с индекса from текущего хранилища
    /// в хранилище dst по индексу to.
    void copy_data(size_t from, Storage* dst, size_t to) const;

    /// @brief Поменять два массива данных местами
    template <typename T>
    void swap(Storable<T> var1, Storable<T> var2) {
        std::swap(m_data[var1.index], m_data[var2.index]);
    }

    /// @brief Вывести имена буферов в строку через запятую
    void print_names() const;

    /// @brief Вывести в консоль массивы данных. Массивы пользовательских
    /// типов не выводятся, только имена и размеры типов данных
    template<typename T>
    void print(Storable<T> var) const;

    /// @brief Для списка переменных типа `Storable<T1>, Storable<T2>, ...`
    /// находятся места в существующем хранилище, возможно, с заменой уже
    /// существующих данных. Возвращается кортеж с теми же типами
    /// `Storable<T1>, Storable<T2>, ...` которые указывают на нужные
    /// массивы данных в хранилище.
    /// @param vars Переменные типа `Storable<T1>, Storable<T2>, ...`
    /// @return Кортеж переменных типа `<Storable<T1>, Storable<T2>, ...>`, который
    /// соответствует входным аргументам.
    template <typename... Vars>
    std::tuple<std::remove_cvref_t<Vars>...> add_replace(
        const Storage& s, const std::tuple<Vars...>& vars);

private:
    size_t                   m_size;  ///< Длина всех массивов данных
    std::vector<Buffer>      m_data;  ///< Массивы данных
    std::vector<std::string> m_names; ///< Массив имён данных
};

// ============================================================================
//                        Реализации шаблонных функций
// ============================================================================

inline bool Storage::contain(const std::string &name) const {
    for (const auto& ex_name: m_names) {
        if (ex_name == name) return true;
    }
    return false;
}

template <typename T>
bool Storage::contain(const std::string &name) const {
    for (int idx = 0; idx < m_data.size(); ++idx) {
        if (m_names[idx] == name) {
            return m_data[idx].support<T>();
        }
    }
    return false;
}

template <typename T>
Storable<T> Storage::find(const std::string &name) const {
    static_assert(!std::is_array_v<T> || (std::is_array_v<T> && std::extent_v<T> > 0),
        "Scalar type or fixed-size array (int[3] for example)");

    for (int idx = 0; idx < m_data.size(); ++idx) {
        if (m_names[idx] == name) {
            if (m_data[idx].support<T>()) {
                return Storable<T>{idx};
            }
            throw std::runtime_error("Already contain unsuitable field '" + name + "'");
        }
    }
    return {};
}

template <typename T>
Storable<T> Storage::find(const std::string &name, int count) const {
    static_assert(std::is_array_v<T> && std::extent_v<T> == 0,
        "Only dynamic size array (int[] for example)");

    for (int idx = 0; idx < m_data.size(); ++idx) {
        if (m_names[idx] == name) {
            if (m_data[idx].support<T>() && m_data[idx].count() == count) {
                return Storable<T>{idx, count};
            }
            throw std::runtime_error("Already contain unsuitable field '" + name + "'");
        }
    }
    return {};
}

template<typename T>
Storable<T> Storage::add(const std::string &name) {
    static_assert(!std::is_array_v<T> || (std::is_array_v<T> && std::extent_v<T> > 0),
        "Scalar type or fixed-size array (int[3] for example)");

    // Проверка на наличие массива данных с таким именем
    Storable<T> var = find<T>(name);
    if (var) return var;

    var = Storable<T>{m_data.size()};
    m_data.emplace_back(Buffer::make<T>(m_size));
    m_names.emplace_back(name);
    return var;
}

template<typename T>
Storable<T> Storage::add(const std::string &name, int count) {
    static_assert(std::is_array_v<T> && std::extent_v<T> == 0,
        "Only dynamic size array (int[] for example)");

    if (count <= 0) {
        throw std::runtime_error("Storable \"" + name + "\" wrong count <= 0");
    }

    // Проверка на наличие массива данных с таким именем
    Storable<T> var = find<T>(name, count);
    if (var) return var;

    var = Storable<T>{m_data.size(), count};
    m_data.emplace_back(Buffer::make<T>(count, m_size));
    m_names.emplace_back(name);
    return var;
}

template<typename T>
void Storage::pop(Storable<T> type) {
    if (m_data.empty()) return;
    if (type.index != m_data.size() - 1) {
        throw std::runtime_error("Storage::pop error: not the last field");
    }
    auto idx = type.index;
    if (m_data[idx].type_sizeof() != sizeof(T)) {
        throw std::runtime_error("Storage::pop error: sizeof mismatch");
    }
    m_data.pop_back();
    m_names.pop_back();
}

template<typename T>
void Storage::print(Storable<T> var) const {
    if (m_data.size() <= var.index) {
        throw std::out_of_range("Storable #" + std::to_string(var.index) + " does not exists");
    }
    if (!m_data[var.index].template support<T>()) {
        throw std::runtime_error("Buffer doesn't support type T");
    }
    m_data[var.index].template print<T>(m_names[var.index]);
}

template <typename... Vars>
std::tuple<std::remove_cvref_t<Vars>...> Storage::add_replace(
    const Storage& s, const std::tuple<Vars...>& vars) {
    soa::assert_storable<Vars...>();

    // Число переменных
    constexpr int n_vars = sizeof...(Vars);

    // Копируем имена
    m_names.resize(n_vars, "");
    [&]<size_t... I>(std::index_sequence<I...>) {
        ((m_names[I] = s.m_names[std::get<I>(vars).index]), ...);
    }(std::make_index_sequence<n_vars>{});

    // Заменяем буферы на новые
    m_data.resize(n_vars, Buffer::dummy());
    [&]<size_t... I>(std::index_sequence<I...>) {
        (m_data[I].replace(s.m_data[I], m_size), ...);
    }(std::make_index_sequence<n_vars>{});

    // Новые Storable имеют последовательные индексы
    std::tuple<Vars...> res = vars;
    [&]<size_t... I>(std::index_sequence<I...>) {
        ((std::get<I>(res).index = I), ...);
    }(std::make_index_sequence<n_vars>{});

    return res;
}

} // namespace zephyr::mesh