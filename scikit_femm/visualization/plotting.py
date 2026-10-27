import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

from skfem import Basis
from skfem.visuals.matplotlib import draw, plot


def plot_solution(
    problem,
    u,
    *,
    show_geometry=True,
    show_mesh=False,
    save_prefix=None,
):
    """
    Plot nodal Aphi/Az solution and elementwise B magnitude.

    For axi:
        horizontal axis = r
        vertical axis   = z

    For planar:
        horizontal axis = x
        vertical axis   = y
    """

    basis = Basis(problem.skmesh, problem.elemtype)

    u_plot = np.real(u)

    # ------------------------------------------------------------------
    # 1) Vector potential plot
    # ------------------------------------------------------------------

    fig1, ax1 = plt.subplots(figsize=(8, 6))

    plot(
        basis,
        u_plot,
        ax=ax1,
        shading="gouraud",
        colorbar=True,
        nrefs=2,
    )

    if show_mesh:
        ax1.triplot(
            problem.skmesh.p[0],
            problem.skmesh.p[1],
            problem.skmesh.t.T,
            linewidth=0.15,
            color="k",
            alpha=0.35,
        )

    if show_geometry:
        draw_problem_geometry(
            problem,
            ax1,
            color="k",
            linewidth=1.4,
            alpha=1.0,
        )

    if problem.geomtype == "axi":
        ax1.set_xlabel("r [m]")
        ax1.set_ylabel("z [m]")
        ax1.set_title("Magnetic vector potential Aphi")
    else:
        ax1.set_xlabel("x [m]")
        ax1.set_ylabel("y [m]")
        ax1.set_title("Magnetic vector potential Az")

    ax1.set_aspect("equal")

    if save_prefix is not None:
        fig1.savefig(f"{save_prefix}_A.png", dpi=200, bbox_inches="tight")

    # ------------------------------------------------------------------
    # 2) Elementwise B magnitude plot
    # ------------------------------------------------------------------

    Bmag = problem.compute_Bmag_elem(u)

    p = problem.skmesh.p
    t = problem.skmesh.t

    triang = mtri.Triangulation(
        p[0],
        p[1],
        triangles=t.T,
    )

    fig2, ax2 = plt.subplots(figsize=(8, 6))

    im = ax2.tripcolor(
        triang,
        facecolors=Bmag,
        shading="flat",
    )

    if show_mesh:
        ax2.triplot(
            triang,
            linewidth=0.15,
            color="k",
            alpha=0.35,
        )

    if show_geometry:
        draw_problem_geometry(
            problem,
            ax2,
            color="k",
            linewidth=1.4,
            alpha=1.0,
        )

    fig2.colorbar(im, ax=ax2, label="|B| [T]")

    if problem.geomtype == "axi":
        ax2.set_xlabel("r [m]")
        ax2.set_ylabel("z [m]")
        ax2.set_title("Magnetic flux density magnitude |B|")
    else:
        ax2.set_xlabel("x [m]")
        ax2.set_ylabel("y [m]")
        ax2.set_title("Magnetic flux density magnitude |B|")

    ax2.set_aspect("equal")

    if save_prefix is not None:
        fig2.savefig(f"{save_prefix}_Bmag.png", dpi=200, bbox_inches="tight")

    plt.show()

    return fig1, ax1, fig2, ax2



def export_solution_vtk(problem, u, filename="solenoid_solution.vtk"):
    """
    Export nodal solution to VTK for ParaView or other VTK viewers.
    """

    u_plot = np.real(u)

    problem.skmesh.save(
        filename,
        point_data={
            "A": u_plot,
        },
    )

    return filename

def plot_flux_lines_axisym(
    problem,
    u,
    *,
    nlevels=30,
    show_geometry=True,
    show_mesh=False,
    background="Bmag",   # "Bmag", "Aphi", or None
    cmap="viridis",
    contour_color="w",
    contour_linewidth=0.8,
    geometry_color="k",
    geometry_linewidth=1.4,
    title=None,
    save_prefix=None,
):
    """
    Axisymmetric flux-line plot.

    Flux lines are contours of
        psi = r * Aphi
    """

    if problem.geomtype != "axi":
        raise ValueError("plot_flux_lines_axisym only works for geomtype='axi'.")

    p = problem.skmesh.p
    t = problem.skmesh.t

    r_nodes = p[0]
    z_nodes = p[1]

    triang = mtri.Triangulation(
        r_nodes,
        z_nodes,
        triangles=t.T,
    )

    Aphi = np.real(np.asarray(u).reshape(-1))

    # Axisymmetric flux function.
    psi = r_nodes * Aphi

    fig, ax = plt.subplots(figsize=(8, 8))

    if background == "Bmag":
        Bmag = problem.compute_Bmag_elem(u)

        im = ax.tripcolor(
            triang,
            facecolors=Bmag,
            shading="flat",
            cmap=cmap,
        )

        cbar = fig.colorbar(im, ax=ax)
        cbar.set_label("|B| [T]")

    elif background == "Aphi":
        im = ax.tripcolor(
            triang,
            Aphi,
            shading="gouraud",
            cmap=cmap,
        )

        cbar = fig.colorbar(im, ax=ax)
        cbar.set_label("Aphi")

    elif background is None:
        pass

    else:
        raise ValueError("background must be 'Bmag', 'Aphi', or None.")

    ax.tricontour(
        triang,
        psi,
        levels=nlevels,
        colors=contour_color,
        linewidths=contour_linewidth,
    )

    if show_mesh:
        ax.triplot(
            triang,
            linewidth=0.15,
            color="k",
            alpha=0.35,
        )

    if show_geometry:
        draw_problem_geometry(
            problem,
            ax,
            color=geometry_color,
            linewidth=geometry_linewidth,
            alpha=1.0,
        )

    ax.set_xlabel("r [m]")
    ax.set_ylabel("z [m]")
    ax.set_aspect("equal")

    if title is None:
        ax.set_title("Axisymmetric magnetic flux lines: contours of psi = r Aphi")
    else:
        ax.set_title(title)

    if save_prefix is not None:
        fig.savefig(f"{save_prefix}_fluxlines.png", dpi=200, bbox_inches="tight")

    plt.tight_layout()
    plt.show()

    return fig, ax



def _node_xy_scaled(node, scale):
    return scale * float(node.x), scale * float(node.y)


def _arc_points_scaled(arc, scale, n=80):
    """
    Return plotted points of a circular arc.

    Assumes:
        arc.start_pt
        arc.center_pt
        arc.end_pt

    The shortest angular direction is used for plotting. This is usually
    correct for FEMM/Gmsh-style arc segments below 180 degrees.
    """

    x0, y0 = _node_xy_scaled(arc.start_pt, scale)
    xc, yc = _node_xy_scaled(arc.center_pt, scale)
    x1, y1 = _node_xy_scaled(arc.end_pt, scale)

    R = np.hypot(x0 - xc, y0 - yc)

    th0 = np.arctan2(y0 - yc, x0 - xc)
    th1 = np.arctan2(y1 - yc, x1 - xc)

    dth = (th1 - th0) % (2.0 * np.pi)

    # Draw the shorter arc unless the arc is exactly around pi.
    if dth > np.pi:
        dth -= 2.0 * np.pi

    theta = th0 + np.linspace(0.0, dth, n)

    x = xc + R * np.cos(theta)
    y = yc + R * np.sin(theta)

    return x, y


def draw_problem_geometry(
    problem,
    ax,
    *,
    color="k",
    linewidth=1.2,
    alpha=1.0,
    draw_lines=True,
    draw_arcs=True,
    draw_blocklabels=False,
    blocklabel_color="white",
    blocklabel_size=8,
):
    """
    Overlay original CAD/problem geometry on a matplotlib axis.

    This draws the original line and arc objects, not the finite element mesh.
    Coordinates are converted to SI using problem.unit.
    """

    scale = float(getattr(problem, "unit", 1.0))

    if draw_lines:
        for line in problem.lines.values():
            x0, y0 = _node_xy_scaled(line.start_pt, scale)
            x1, y1 = _node_xy_scaled(line.end_pt, scale)

            ax.plot(
                [x0, x1],
                [y0, y1],
                color=color,
                linewidth=linewidth,
                alpha=alpha,
                solid_capstyle="round",
            )

    if draw_arcs:
        for arc in problem.arcs.values():
            x, y = _arc_points_scaled(arc, scale)

            ax.plot(
                x,
                y,
                color=color,
                linewidth=linewidth,
                alpha=alpha,
                solid_capstyle="round",
            )

    if draw_blocklabels:
        # blocklabel.x and blocklabel.y are already stored in SI in add_blocklabel().
        for label in problem.blocklabels.values():
            text = getattr(label, "blockname", None)
            if text is None:
                continue

            ax.text(
                label.x,
                label.y,
                str(text),
                color=blocklabel_color,
                fontsize=blocklabel_size,
                ha="center",
                va="center",
            )

    return ax

from matplotlib.animation import FuncAnimation, PillowWriter


def plot_temperature_solution(
    problem,
    T,
    *,
    show_geometry=True,
    show_mesh=False,
    title=None,
    colorbar_label="T [K]",
    save_prefix=None,
    cmap="inferno",
):
    """Plot scalar nodal temperature solution on the FE mesh.

    Requirements in visu.py:
        import numpy as np
        import matplotlib.pyplot as plt
        import matplotlib.tri as mtri
        from matplotlib.animation import FuncAnimation, PillowWriter
    """
    T = np.real(np.asarray(T).reshape(-1))

    p = problem.skmesh.p
    t = problem.skmesh.t
    triang = mtri.Triangulation(p[0], p[1], triangles=t.T)

    fig, ax = plt.subplots(figsize=(8, 6))

    im = ax.tripcolor(
        triang,
        T,
        shading="gouraud",
        cmap=cmap,
    )

    if show_mesh:
        ax.triplot(
            triang,
            linewidth=0.15,
            color="k",
            alpha=0.35,
        )

    if show_geometry:
        draw_problem_geometry(
            problem,
            ax,
            color="k",
            linewidth=1.2,
            alpha=1.0,
        )

    fig.colorbar(im, ax=ax, label=colorbar_label)

    if problem.geomtype == "axi":
        ax.set_xlabel("r [m]")
        ax.set_ylabel("z [m]")
    else:
        ax.set_xlabel("x [m]")
        ax.set_ylabel("y [m]")

    ax.set_aspect("equal")
    ax.set_title(title or "Temperature field")
    plt.tight_layout()

    if save_prefix is not None:
        fig.savefig(f"{save_prefix}_temperature.png", dpi=200, bbox_inches="tight")

    return fig, ax


def animate_temperature_history(
    problem,
    solutions,
    *,
    times=None,
    show_geometry=True,
    show_mesh=False,
    interval=200,
    repeat=True,
    save_path=None,
    fps=5,
    title_prefix="Temperature",
    colorbar_label="T [K]",
    in_celsius=False,
    cmap="inferno",
):
    """Animate a transient temperature history on the FE mesh.

    Parameters
    ----------
    problem:
        HeatProblem-like object with skmesh, geomtype, and geometry references.
    solutions:
        Sequence of nodal temperature vectors, e.g. solver.solutions or T_hist.
    times:
        Optional sequence of time values with the same length as solutions.
    save_path:
        If given, save the animation. For GIF output use e.g.
        save_path="heating.gif".
    in_celsius:
        If True, plot T - 273.15 and label in degC.

    Returns
    -------
    fig, ax, anim
        Keep the returned anim object alive until plt.show() or saving finishes.
    """
    if solutions is None or len(solutions) == 0:
        raise ValueError("solutions must contain at least one temperature field.")

    T_hist = [np.real(np.asarray(T).reshape(-1)) for T in solutions]

    if times is not None and len(times) != len(T_hist):
        raise ValueError("times and solutions must have the same length.")

    if in_celsius:
        T_hist = [T - 273.15 for T in T_hist]
        colorbar_label = "T [degC]"

    Tmin = min(float(np.min(T)) for T in T_hist)
    Tmax = max(float(np.max(T)) for T in T_hist)

    # Avoid a singular color scale for the initial all-equal field.
    if np.isclose(Tmin, Tmax):
        pad = max(abs(Tmin), 1.0) * 1.0e-6
        Tmin -= pad
        Tmax += pad

    p = problem.skmesh.p
    t = problem.skmesh.t
    triang = mtri.Triangulation(p[0], p[1], triangles=t.T)

    fig, ax = plt.subplots(figsize=(8, 6))

    mesh_artist = ax.tripcolor(
        triang,
        T_hist[0],
        shading="gouraud",
        cmap=cmap,
        vmin=Tmin,
        vmax=Tmax,
    )

    if show_mesh:
        ax.triplot(
            triang,
            linewidth=0.15,
            color="k",
            alpha=0.35,
        )

    if show_geometry:
        draw_problem_geometry(
            problem,
            ax,
            color="k",
            linewidth=1.2,
            alpha=1.0,
        )

    fig.colorbar(mesh_artist, ax=ax, label=colorbar_label)

    if problem.geomtype == "axi":
        ax.set_xlabel("r [m]")
        ax.set_ylabel("z [m]")
    else:
        ax.set_xlabel("x [m]")
        ax.set_ylabel("y [m]")

    ax.set_aspect("equal")

    def _frame_title(i):
        if times is None:
            return f"{title_prefix} - frame {i}"
        return f"{title_prefix} - t = {float(times[i]):.3f} s"

    title = ax.set_title(_frame_title(0))

    def _update(i):
        mesh_artist.set_array(T_hist[i])
        title.set_text(_frame_title(i))
        return mesh_artist, title

    anim = FuncAnimation(
        fig,
        _update,
        frames=len(T_hist),
        interval=interval,
        repeat=repeat,
        blit=False,
    )

    if save_path is not None:
        anim.save(save_path, writer=PillowWriter(fps=fps))

    plt.tight_layout()
    return fig, ax, anim
