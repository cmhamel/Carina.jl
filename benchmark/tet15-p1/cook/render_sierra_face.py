"""Element-mean pressure on the front face z = 10 of the deformed Cook's membrane, from Sierra/SM output.

    python3 benchmark/tet15-p1/cook/render_sierra_face.py <out.png> <limit|auto> <label>=<cook.e> ...

One panel per run, in the order given.  The elements drawn are those with a face whose three corner
vertices have reference z = 10 (the largest z of the mesh); each such face is drawn as the triangle of
its corner vertices at the deformed position, at the last output time, colored by the element mean
p = -(stress_xx + stress_yy + stress_zz)/3 of the element (Sierra/SM element stress); for a label
containing SR4 (TET15-SR4), the mean of the pressure at its 4 reduced points, the pressure of its
internal force.  <limit> bounds the color scale, symmetric about zero; "auto" takes the
99th percentile of |p| over the drawn elements of the runs whose label contains CT10, SR4 or P1.
Color map: ParaView's Rainbow Uniform (punch/rainbow-uniform.json)."""
import os, sys
import numpy as np
import netCDF4
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import json
from matplotlib.colors import LinearSegmentedColormap
_pts = np.array(json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "punch",
                                            "rainbow-uniform.json")))).reshape(-1, 4)
RAINBOW_UNIFORM = LinearSegmentedColormap.from_list(
    "rainbow_uniform", list(zip((_pts[:, 0] - _pts[0, 0]) / (_pts[-1, 0] - _pts[0, 0]), _pts[:, 1:])))

out, limit = sys.argv[1], sys.argv[2]
runs = [a.rsplit("=", 1) for a in sys.argv[3:]]
FACES = ((0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3))


def face_data(path, label):
    d = netCDF4.Dataset(path)
    X = np.stack([d["coordx"][:], d["coordy"][:], d["coordz"][:]], axis=1)
    names = list(netCDF4.chartostring(d["name_nod_var"][:]))
    U = np.stack([d[f"vals_nod_var{names.index('displacement_' + c) + 1}"][-1, :] for c in "xyz"], axis=1)
    enames = list(netCDF4.chartostring(d["name_elem_var"][:]))
    if "SR4" in label:
        # The element stress of this output is not the stress of the internal force of TET15-SR4,
        # whose pressure comes from its 4 reduced points (hydrostatic_stress_16..19, p = -value).
        p = -np.mean([np.asarray(d[f"vals_elem_var{enames.index(f'hydrostatic_stress_{q}') + 1}eb1"][-1, :])
                      for q in range(16, 20)], axis=0)
    else:
        s = sum(d[f"vals_elem_var{enames.index(k) + 1}eb1"][-1, :] for k in ("stress_xx", "stress_yy", "stress_zz"))
        p = -np.asarray(s) / 3
    conn = np.asarray(d["connect1"][:]) - 1
    zmax = X[:, 2].max()
    tris, vals = [], []
    for e, c in enumerate(conn):
        on = np.isclose(X[c[:4], 2], zmax)
        for f in FACES:
            if on[list(f)].all():
                tris.append(c[list(f)]); vals.append(p[e])
    return X + U, np.array(tris), np.array(vals)


data = [(label, *face_data(path, label)) for label, path in runs]
if limit == "auto":
    sel = np.concatenate([v for label, _, _, v in data if any(k in label for k in ("CT10", "SR4", "P1"))])
    lim = float(np.percentile(np.abs(sel), 99))
else:
    lim = float(limit)
norm = Normalize(-lim, lim)
fig, axes = plt.subplots(1, len(data), figsize=(2.6 * len(data) + 0.8, 3.6))
for ax, (label, x, tris, v) in zip(np.atleast_1d(axes), data):
    ax.tripcolor(x[:, 0], x[:, 1], tris, facecolors=v, cmap=RAINBOW_UNIFORM, norm=norm,
                 edgecolors="k", linewidth=0.15)
    ax.set_aspect("equal"); ax.set_axis_off()
    ax.set_title(label, fontsize=11)
    print(f"{label}: {len(v)} faces, p from {v.min():.2f} to {v.max():.2f}")
cax = fig.add_axes([0.93, 0.15, 0.012, 0.7])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=RAINBOW_UNIFORM), cax=cax)
cb.set_label("p = −tr σ / 3")
fig.subplots_adjust(left=0.01, right=0.91, wspace=0.05)
fig.savefig(out, dpi=200)
print(f"limit {lim:.2f}; written {out}")
