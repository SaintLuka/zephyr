from ...zeppy.geom.generator import (
    Circle as Circle,
    BaseNode as BaseNode,
    BlockStructured as BlockStructured,
)

# Добавляем метод *после* определения класса
def plot_layout(self):
    import matplotlib.pyplot as plt

    plt.figure(dpi = 175)
    ax = plt.gca()
    ax.set_title('BlockStructured Layout')
    ax.set_aspect('equal')

    # Очертания блоков
    outlines = self.outlines()
    for xs, ys in outlines:
        ax.plot(xs, ys, linestyle="solid", color="black", marker=".")

    # Базовые вершины
    xb, yb = self.base_nodes()
    ax.plot(xb, yb, linestyle="none", marker='o')

    # Центры блоков
    xc, yc = self.centers()
    for i in range(len(xc)):
        ax.text(xc[i], yc[i], "$B_{%d}$" % i, ha = "center", va = "center")

    plt.tight_layout()
    plt.show()


BlockStructured.plot_layout = plot_layout