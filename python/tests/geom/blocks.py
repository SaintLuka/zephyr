import numpy as np
import matplotlib.pyplot as plt

from zephyr.geom import Boundary
from zephyr.geom.generator import Circle, BaseNode, BlockStructured

xmin = 0.0
xmax = 2.5
ymin = -1.5
ymax = 1.5
xc = 0.8
yc = 0.0
r0 = 0.2

xi = 1.1
x_l = xc - xi * r0
x_r = xc + xi * r0
y_b = yc - xi * r0
y_t = yc + xi * r0

a = r0 / np.sqrt(2.0)

# Задаем базисные вершины для блоков
v1 = BaseNode(xmin, ymin)
v2 = BaseNode(x_l,  ymin)
v3 = BaseNode(x_r,  ymin)
v4 = BaseNode(xmax, ymin)

v5 = BaseNode(xmin, y_b)
v6 = BaseNode(x_l,  y_b)
v7 = BaseNode(x_r,  y_b)
v8 = BaseNode(xmax, y_b)

v9  = BaseNode(xc - a, yc - a)
v10 = BaseNode(xc + a, yc - a)
v11 = BaseNode(xc - a, yc + a)
v12 = BaseNode(xc + a, yc + a)

v13 = BaseNode(xmin, y_t)
v14 = BaseNode(x_l,  y_t)
v15 = BaseNode(x_r,  y_t)
v16 = BaseNode(xmax, y_t)

v17 = BaseNode(xmin, ymax)
v18 = BaseNode(x_l,  ymax)
v19 = BaseNode(x_r,  ymax)
v20 = BaseNode(xmax, ymax)

# Генератор сетки
blocks = BlockStructured()

print(type(blocks))

blocks += [v1, v6, v2, v5]
blocks += [v2, v3, v7, v6]
blocks += [v3, v8, v4, v7]
blocks += [v5, v13, v6, v14]
blocks += [v9, v6, v11, v14]
blocks += [v6, v7, v10, v9]
blocks += [v7, v10, v15, v12]
blocks += [v11, v15, v12, v14]
blocks += [v7, v8, v16, v15]
blocks += [v13, v18, v14, v17]
blocks += [v14, v15, v19, v18]
blocks += [v15, v16, v20, v19]

blocks.set_boundary([v1, v5, v13, v17],   Boundary.ZOE)  # Левая граница
blocks.set_boundary([v4, v8, v16, v20],   Boundary.ZOE)  # Правая граница
blocks.set_boundary([v1, v2, v3, v4],     Boundary.WALL) # Нижняя граница
blocks.set_boundary([v17, v18, v19, v20], Boundary.WALL) # Верхняя граница

# Окружность в центре области
circle = Circle(r0, xc=xc, yc=yc)
circle.boundary = Boundary.WALL
blocks.set_boundary([v9, v11, v12, v10, v9], circle)

# Выводит топологию
blocks.plot_layout()

# Находит конформное отображение
blocks.optimize()

# Установить по левой/правой границе
blocks.set_size([v1, v5, v13, v17], 160)
blocks.set_size([v4, v8, v16, v20], 160)

# Установить по нижней/верхней границе
#blocks.set_size([v1, v2, v3, v4], 160)
#blocks.set_size([v17, v18, v19, v20], 160)

# По радиусу кольца (допустим, более плоские ячейки)
#blocks.set_size(v6, v9, 30)

# Установить по внутреннему кольцу
#blocks.set_size([v9, v10, v12, v11, v9], 40)

print(blocks.__doc__)