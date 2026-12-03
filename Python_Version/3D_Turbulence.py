import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.fft import dct, idct, fft, ifft, rfft, irfft

# ---------------------------------------------------------------------------
# 3D turbulent channel flow, staggered (MAC) grid
#
#   x : streamwise, periodic          z : spanwise, periodic
#   y : wall-normal, no-slip walls at y = 0 and y = Ly   (half height h = Ly/2)
#   flow driven by a constant body force F_x (= constant mean pressure gradient)
#
#   Array layout [k (z), j (y), i (x)], cells Nz x Ny x Nx.  All three velocity
#   components carry one ghost layer in every direction:
#     p : (Nz,   Ny,   Nx)     cell centres
#     u : (Nz+2, Ny+2, Nx+2)   x = (i-1)*dx,   y = (j-1/2)*dy, z = (k-1/2)*dz
#     v : (Nz+2, Ny+1, Nx+2)   x = (i-1/2)*dx, y = j*dy,       z = (k-1/2)*dz
#     w : (Nz+2, Ny+2, Nx+2)   x = (i-1/2)*dx, y = (j-1/2)*dy, z = (k-1)*dz
#
#   Periodic directions: the unknown faces are i = 1..Nx (u) and k = 1..Nz (w);
#   the face at x = Lx is the same as the one at x = 0, so the ghost planes are
#   copies:  a[0] = a[-2],  a[-1] = a[1].
#   Walls: v is set to 0 ON the wall (v[:,0], v[:,-1]); u and w use a ghost row
#   with reflection (a_ghost = -a_first_row  ->  a = 0 at the wall).
#
#   Time stepping : Wray low-storage RK3, projection at every stage
#   Poisson       : FFT in x and z, DCT-II in y (Neumann), modified wavenumbers
#                   consistent with the discrete div(grad) -> div = 1e-15
# ---------------------------------------------------------------------------


def apply_bc(u, v, w):
    # walls (y)
    u[:, 0, :] = -u[:, 1, :]
    u[:, -1, :] = -u[:, -2, :]
    v[:, 0, :] = 0.0
        v[:, -1, :] = 0.0
    w[:, 0, :] = -w[:, 1, :]
    w[:, -1, :] = -w[:, -2, :]
    # periodic x and z
    for a in (u, v, w):
        a[:, :, 0] = a[:, :, -2]
        a[:, :, -1] = a[:, :, 1]
        a[0, :, :] = a[-2, :, :]
        a[-1, :, :] = a[1, :, :]


def compute_divergence(u, v, w, dx, dy, dz):
    return ((u[1:-1, 1:-1, 2:] - u[1:-1, 1:-1, 1:-1]) / dx
            + (v[1:-1, 1:, 1:-1] - v[1:-1, :-1, 1:-1]) / dy
            + (w[2:, 1:-1, 1:-1] - w[1:-1, 1:-1, 1:-1]) / dz)


def compute_momentum_rhs(u, v, w, dx, dy, dz, nu, F_x):
    """-(advection) + nu*(laplacian) + F_x  (conservative, 2nd-order central).
    Returns rhs_u (Nz,Ny,Nx), rhs_v (Nz,Ny-1,Nx), rhs_w (Nz,Ny,Nx)."""

    # ---------------- u equation ----------------
    uc = 0.5 * (u[1:-1, 1:-1, :-1] + u[1:-1, 1:-1, 1:])                      # (Nz,Ny,Nx+1)
    adv_u = (uc[:, :, 1:]**2 - uc[:, :, :-1]**2) / dx

    u_ey = 0.5 * (u[1:-1, :-1, 1:-1] + u[1:-1, 1:, 1:-1])                    # (Nz,Ny+1,Nx)
    v_ex = 0.5 * (v[1:-1, :, :-2] + v[1:-1, :, 1:-1])
    f = v_ex * u_ey
    adv_u += (f[:, 1:, :] - f[:, :-1, :]) / dy

    u_ez = 0.5 * (u[:-1, 1:-1, 1:-1] + u[1:, 1:-1, 1:-1])                    # (Nz+1,Ny,Nx)
    w_ex = 0.5 * (w[1:, 1:-1, :-2] + w[1:, 1:-1, 1:-1])
    f = w_ex * u_ez
    adv_u += (f[1:] - f[:-1]) / dz

    uI = u[1:-1, 1:-1, 1:-1]
    diff_u = ((u[1:-1, 1:-1, 2:] - 2.0 * uI + u[1:-1, 1:-1, :-2]) / dx**2
              + (u[1:-1, 2:, 1:-1] - 2.0 * uI + u[1:-1, :-2, 1:-1]) / dy**2
              + (u[2:, 1:-1, 1:-1] - 2.0 * uI + u[:-2, 1:-1, 1:-1]) / dz**2)

    # ---------------- v equation ----------------
    vc = 0.5 * (v[1:-1, :-1, 1:-1] + v[1:-1, 1:, 1:-1])                      # (Nz,Ny,Nx)
    adv_v = (vc[:, 1:, :]**2 - vc[:, :-1, :]**2) / dy

    u_ey = 0.5 * (u[1:-1, 1:-2, 1:] + u[1:-1, 2:-1, 1:])                     # (Nz,Ny-1,Nx+1)
    v_ex = 0.5 * (v[1:-1, 1:-1, :-1] + v[1:-1, 1:-1, 1:])
    f = u_ey * v_ex
    adv_v += (f[:, :, 1:] - f[:, :, :-1]) / dx

    w_ey = 0.5 * (w[1:, 1:-2, 1:-1] + w[1:, 2:-1, 1:-1])                     # (Nz+1,Ny-1,Nx)
    v_ez = 0.5 * (v[:-1, 1:-1, 1:-1] + v[1:, 1:-1, 1:-1])
    f = w_ey * v_ez
    adv_v += (f[1:] - f[:-1]) / dz

    vI = v[1:-1, 1:-1, 1:-1]
    diff_v = ((v[1:-1, 1:-1, 2:] - 2.0 * vI + v[1:-1, 1:-1, :-2]) / dx**2
              + (v[1:-1, 2:, 1:-1] - 2.0 * vI + v[1:-1, :-2, 1:-1]) / dy**2
              + (v[2:, 1:-1, 1:-1] - 2.0 * vI + v[:-2, 1:-1, 1:-1]) / dz**2)

    # ---------------- w equation ----------------
    wc = 0.5 * (w[:-1, 1:-1, 1:-1] + w[1:, 1:-1, 1:-1])                      # (Nz+1,Ny,Nx)
    adv_w = (wc[1:]**2 - wc[:-1]**2) / dz

    u_ez = 0.5 * (u[:-2, 1:-1, 1:] + u[1:-1, 1:-1, 1:])                      # (Nz,Ny,Nx+1)
    w_ex = 0.5 * (w[1:-1, 1:-1, :-1] + w[1:-1, 1:-1, 1:])
    f = u_ez * w_ex
    adv_w += (f[:, :, 1:] - f[:, :, :-1]) / dx

    v_ez = 0.5 * (v[:-2, :, 1:-1] + v[1:-1, :, 1:-1])                        # (Nz,Ny+1,Nx)
    w_ey = 0.5 * (w[1:-1, :-1, 1:-1] + w[1:-1, 1:, 1:-1])
    f = v_ez * w_ey
    adv_w += (f[:, 1:, :] - f[:, :-1, :]) / dy

    wI = w[1:-1, 1:-1, 1:-1]
    diff_w = ((w[1:-1, 1:-1, 2:] - 2.0 * wI + w[1:-1, 1:-1, :-2]) / dx**2
              + (w[1:-1, 2:, 1:-1] - 2.0 * wI + w[1:-1, :-2, 1:-1]) / dy**2
              + (w[2:, 1:-1, 1:-1] - 2.0 * wI + w[:-2, 1:-1, 1:-1]) / dz**2)

    return (-adv_u + nu * diff_u + F_x,
            -adv_v + nu * diff_v,
            -adv_w + nu * diff_w)


def make_poisson_eigenvalues(Nx, Ny, Nz, dx, dy, dz):
    """Eigenvalues of the discrete Laplacian: periodic in x (rfft) and z (fft),
    Neumann in y (DCT-II). Shape (Nz, Ny, Nx//2+1)."""
    mx = np.arange(Nx // 2 + 1)
    my = np.arange(Ny)
    mz = np.arange(Nz)
    lam_x = (2.0 * np.cos(2.0 * np.pi * mx / Nx) - 2.0) / dx**2
    lam_y = (2.0 * np.cos(np.pi * my / Ny) - 2.0) / dy**2
    lam_z = (2.0 * np.cos(2.0 * np.pi * mz / Nz) - 2.0) / dz**2
    lam = lam_z[:, None, None] + lam_y[None, :, None] + lam_x[None, None, :]
    lam[0, 0, 0] = 1.0           # mean mode: set to zero below
    return lam


def solve_pressure_Poisson(u, v, w, dx, dy, dz, lam):
    rhs = compute_divergence(u, v, w, dx, dy, dz)
    Nz, Ny, Nx = rhs.shape
    r = dct(rhs, type=2, axis=1, norm="ortho")
    r = rfft(r, axis=2)
    r = fft(r, axis=0)
    r = r / lam
    r[0, 0, 0] = 0.0
    r = ifft(r, axis=0)
    r = irfft(r, n=Nx, axis=2)
    return idct(r, type=2, axis=1, norm="ortho")


def project_velocity(u, v, w, phi, dx, dy, dz):
    un = u[1:-1, 1:-1, 1:-1] - (phi - np.roll(phi, 1, axis=2)) / dx
    vn = v[1:-1, 1:-1, 1:-1] - (phi[:, 1:, :] - phi[:, :-1, :]) / dy
    wn = w[1:-1, 1:-1, 1:-1] - (phi - np.roll(phi, 1, axis=0)) / dz
    return un, vn, wn


def project_initial(u, v, w, dx, dy, dz, lam):
    """Make an arbitrary initial field divergence free."""
    apply_bc(u, v, w)
    phi = solve_pressure_Poisson(u, v, w, dx, dy, dz, lam)
    un, vn, wn = project_velocity(u, v, w, phi, dx, dy, dz)
    u[1:-1, 1:-1, 1:-1] = un
    v[1:-1, 1:-1, 1:-1] = vn
    w[1:-1, 1:-1, 1:-1] = wn
    apply_bc(u, v, w)


def rk3_advance_momentum(u, v, w, dt, dx, dy, dz, nu, rho, F_x, cff_rk3,
                         RHSS_u, RHSS_v, RHSS_w, lam):
    """Wray low-storage RK3 with a projection at every stage:
         u^k = u^(k-1) + dt*(gamma_k f(u^(k-1)) + zeta_k f(u^(k-2)))  -> projected."""
    u_stage = u[1:-1, 1:-1, 1:-1].copy()
    v_stage = v[1:-1, 1:-1, 1:-1].copy()
    w_stage = w[1:-1, 1:-1, 1:-1].copy()
    p = None

    for it in range(3):
        fct_1 = cff_rk3[0, it] * dt
        fct_2 = cff_rk3[1, it] * dt
        fct_3 = fct_1 + fct_2

        u[1:-1, 1:-1, 1:-1] = u_stage
        v[1:-1, 1:-1, 1:-1] = v_stage
        w[1:-1, 1:-1, 1:-1] = w_stage
        apply_bc(u, v, w)

        rhs_u, rhs_v, rhs_w = compute_momentum_rhs(u, v, w, dx, dy, dz, nu, F_x)

        if it == 0:
            RHSS_u[...] = 0.0
            RHSS_v[...] = 0.0
            RHSS_w[...] = 0.0

        u_stage = u_stage + fct_1 * rhs_u + fct_2 * RHSS_u
        v_stage = v_stage + fct_1 * rhs_v + fct_2 * RHSS_v
        w_stage = w_stage + fct_1 * rhs_w + fct_2 * RHSS_w

        u[1:-1, 1:-1, 1:-1] = u_stage
        v[1:-1, 1:-1, 1:-1] = v_stage
        w[1:-1, 1:-1, 1:-1] = w_stage
        apply_bc(u, v, w)

        phi = solve_pressure_Poisson(u, v, w, dx, dy, dz, lam)
        p = rho * phi / fct_3                       # pressure (up to a constant)
        u_stage, v_stage, w_stage = project_velocity(u, v, w, phi, dx, dy, dz)

        RHSS_u[...] = rhs_u
        RHSS_v[...] = rhs_v
        RHSS_w[...] = rhs_w

    u[1:-1, 1:-1, 1:-1] = u_stage
    v[1:-1, 1:-1, 1:-1] = v_stage
    w[1:-1, 1:-1, 1:-1] = w_stage
    apply_bc(u, v, w)
    return p


def cell_centred_velocity(u, v, w):
    uc = 0.5 * (u[1:-1, 1:-1, 1:-1] + u[1:-1, 1:-1, 2:])
    vc = 0.5 * (v[1:-1, :-1, 1:-1] + v[1:-1, 1:, 1:-1])
    wc = 0.5 * (w[1:-1, 1:-1, 1:-1] + w[2:, 1:-1, 1:-1])
    return uc, vc, wc


def compute_vorticity(u, v, w, dx, dy, dz):
    """Cell-centred vorticity. x and z periodic (np.roll), y loses the first and
    last row of cells. Returns three arrays of shape (Nz, Ny-2, Nx)."""
    uc, vc, wc = cell_centred_velocity(u, v, w)

    def ddx(f):
        return (np.roll(f, -1, axis=2) - np.roll(f, 1, axis=2)) / (2.0 * dx)

    def ddz(f):
        return (np.roll(f, -1, axis=0) - np.roll(f, 1, axis=0)) / (2.0 * dz)

    def ddy(f):
        return (f[:, 2:, :] - f[:, :-2, :]) / (2.0 * dy)

    omega_x = ddy(wc) - ddz(vc)[:, 1:-1, :]
    omega_y = ddz(uc)[:, 1:-1, :] - ddx(wc)[:, 1:-1, :]
    omega_z = ddx(vc)[:, 1:-1, :] - ddy(uc)
    return omega_x, omega_y, omega_z


def initial_condition(u, v, w, Ny, dy, Lx, Lz, nu, F_x, h, seed=1, noise=0.15, streak=0.3):
    """Turbulent-like mean profile + streamwise streaks + random 3D noise.
    A laminar field with tiny noise does NOT become turbulent: a finite-amplitude
    trigger is needed."""
    rng = np.random.default_rng(seed)
    u_tau = np.sqrt(F_x * h)
    Nz, Nx = u.shape[0] - 2, u.shape[2] - 2
    y = (np.arange(Ny) + 0.5) * dy
    eta = np.minimum(y, 2 * h - y) / h
    Umean = 18.0 * u_tau * eta ** (1.0 / 7.0)                      # ~ turbulent profile
    zc = (np.arange(Nz) + 0.5) * (Lz / Nz)
    xc = (np.arange(Nx) + 0.5) * (Lx / Nx)
    # streamwise streaks u'(y,z) and weak x-dependent rolls
    streaks = streak * 18.0 * u_tau * np.sin(2 * np.pi * zc / Lz)[:, None, None] \
        * (eta * np.exp(1 - eta))[None, :, None] * (1 + 0.3 * np.sin(2 * np.pi * xc / Lx))[None, None, :]
    u[1:-1, 1:-1, 1:-1] = Umean[None, :, None] + streaks
    # random noise relative to u_tau, in all components
    u[1:-1, 1:-1, 1:-1] += noise * 18.0 * u_tau * 0.2 * rng.standard_normal((Nz, Ny, Nx)) * eta[None, :, None]
    v[1:-1, 1:-1, 1:-1] += noise * 18.0 * u_tau * 0.2 * rng.standard_normal((Nz, Ny - 1, Nx))
    w[1:-1, 1:-1, 1:-1] += noise * 18.0 * u_tau * 0.2 * rng.standard_normal((Nz, Ny, Nx)) * eta[None, :, None]


if __name__ == "__main__":

    # ------------------------------ parameters ------------------------------
    Lx, Ly, Lz = 4.0, 2.0, 1.5
    Nx, Ny, Nz = 64, 64, 48
    h = Ly / 2.0                     # half height
    nu = 1.0e-3
    rho = 1.0
    F_x = 0.01                       # body force -> u_tau = sqrt(F_x*h) = 0.1, Re_tau = u_tau*h/nu = 100
    CFL = 0.9                        # RK3 + central: stability limit ~ sqrt(3)
    dt_max = 0.05
    t_end = 200.0
    t_stats = 100.0                  # start accumulating statistics
    print_every = 100
    save_every_t = 50.0

    dx, dy, dz = Lx / Nx, Ly / Ny, Lz / Nz
    u_tau0 = np.sqrt(F_x * h)
    print(f"Re_tau(target) = {u_tau0 * h / nu:.1f}   "
          f"dx+ = {dx * u_tau0 / nu:.1f}  dy+ = {dy * u_tau0 / nu:.1f}  dz+ = {dz * u_tau0 / nu:.1f}   "
          f"Lx+ = {Lx * u_tau0 / nu:.0f}  Lz+ = {Lz * u_tau0 / nu:.0f}")

    cff_rk3 = np.array([[32.0 / 60.0, 25.0 / 60.0, 45.0 / 60.0],
                        [0.0, -17.0 / 60.0, -25.0 / 60.0]])

    u = np.zeros((Nz + 2, Ny + 2, Nx + 2))
    v = np.zeros((Nz + 2, Ny + 1, Nx + 2))
    w = np.zeros((Nz + 2, Ny + 2, Nx + 2))
    RHSS_u = np.zeros((Nz, Ny, Nx))
    RHSS_v = np.zeros((Nz, Ny - 1, Nx))
    RHSS_w = np.zeros((Nz, Ny, Nx))
    lam = make_poisson_eigenvalues(Nx, Ny, Nz, dx, dy, dz)

    initial_condition(u, v, w, Ny, dy, Lx, Lz, nu, F_x, h)
    project_initial(u, v, w, dx, dy, dz, lam)

    y_c = (np.arange(Ny) + 0.5) * dy
    # statistics accumulators (planar averages over x and z)
    n_stat = 0
    S_u = np.zeros(Ny); S_v = np.zeros(Ny); S_w = np.zeros(Ny)
    S_uu = np.zeros(Ny); S_vv = np.zeros(Ny); S_ww = np.zeros(Ny); S_uv = np.zeros(Ny)

    t = 0.0
    n = 0
    next_save = save_every_t
    t_wall = time.time()
    hist = {"t": [], "Ub": [], "utau": []}

    while t < t_end - 1e-12:
        umax = np.max(np.abs(u)); vmax = np.max(np.abs(v)); wmax = np.max(np.abs(w))
        dt = min(CFL / (umax / dx + vmax / dy + wmax / dz), dt_max, t_end - t)

        p = rk3_advance_momentum(u, v, w, dt, dx, dy, dz, nu, rho, F_x, cff_rk3,
                                 RHSS_u, RHSS_v, RHSS_w, lam)
        t += dt
        n += 1

        uc, vc, wc = cell_centred_velocity(u, v, w)
        Ub = uc.mean()
        # wall shear from the first cell (u = 0 on the wall, distance dy/2), both walls
        tau_w = 0.5 * nu * (uc[:, 0, :].mean() + uc[:, -1, :].mean()) / (0.5 * dy)
        utau = np.sqrt(abs(tau_w))
        hist["t"].append(t); hist["Ub"].append(Ub); hist["utau"].append(utau)

        if t > t_stats:
            Um = uc.mean(axis=(0, 2)); Vm = vc.mean(axis=(0, 2)); Wm = wc.mean(axis=(0, 2))
            up = uc - Um[None, :, None]; vp = vc - Vm[None, :, None]; wp = wc - Wm[None, :, None]
            S_u += Um; S_v += Vm; S_w += Wm
            S_uu += (up**2).mean(axis=(0, 2)); S_vv += (vp**2).mean(axis=(0, 2))
            S_ww += (wp**2).mean(axis=(0, 2)); S_uv += (up * vp).mean(axis=(0, 2))
            n_stat += 1

        if n % print_every == 0 or n == 1:
            div = np.max(np.abs(compute_divergence(u, v, w, dx, dy, dz)))
            print(f"step {n:6d} t = {t:8.2f} dt = {dt:.3e}  Ub = {Ub:.4f}  u_tau = {utau:.4f}  "
                  f"Re_tau = {utau * h / nu:6.1f}  max|div| = {div:.1e}  "
                  f"max|u,v,w| = {umax:.2f},{vmax:.2f},{wmax:.2f}", flush=True)
            if not np.isfinite(Ub):
                raise FloatingPointError("Blow-up: reduce CFL / increase resolution.")

        if t >= next_save:
            np.savez("channel_fields.npz", u=uc, v=vc, w=wc, t=t, dx=dx, dy=dy, dz=dz)
            next_save += save_every_t

    print(f"Done: {n} steps in {time.time() - t_wall:.0f} s")

    # ------------------------------- post-processing -------------------------------
    uc, vc, wc = cell_centred_velocity(u, v, w)
    np.savez("channel_fields.npz", u=uc, v=vc, w=wc, t=t, dx=dx, dy=dy, dz=dz)
    x = (np.arange(Nx) + 0.5) * dx
    z = (np.arange(Nz) + 0.5) * dz

    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    ax[0].plot(hist["t"], hist["Ub"]); ax[0].set_xlabel("t"); ax[0].set_ylabel(r"$U_b$"); ax[0].grid(alpha=.3)
    ax[1].plot(hist["t"], np.array(hist["utau"]) * h / nu)
    ax[1].axhline(u_tau0 * h / nu, color="gray", ls="--", label="target (balance)")
    ax[1].set_xlabel("t"); ax[1].set_ylabel(r"$Re_\tau$"); ax[1].legend(); ax[1].grid(alpha=.3)
    fig.tight_layout()

    if n_stat > 0:
        Um = S_u / n_stat
        utau = np.sqrt(0.5 * nu * (Um[0] + Um[-1]) / (0.5 * dy))
        yp = y_c * utau / nu
        half = Ny // 2
        fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
        ax[0].semilogx(yp[:half], Um[:half] / utau, label="DNS")
        ax[0].semilogx(yp[:half], yp[:half], "k--", lw=.8, label=r"$u^+=y^+$")
        ypl = np.linspace(30, yp[half - 1], 20)
        ax[0].semilogx(ypl, np.log(ypl) / 0.41 + 5.2, "k:", label="log law")
        ax[0].set_xlabel(r"$y^+$"); ax[0].set_ylabel(r"$\langle u\rangle^+$"); ax[0].legend(); ax[0].grid(alpha=.3, which="both")
        for S, lab in ((S_uu, "u'u'"), (S_vv, "v'v'"), (S_ww, "w'w'")):
            ax[1].plot(yp[:half], np.sqrt(S[:half] / n_stat) / utau, label=lab + r"$^{1/2}$")
        ax[1].plot(yp[:half], -S_uv[:half] / n_stat / utau**2, label=r"$-\langle u'v'\rangle^+$")
        ax[1].set_xlabel(r"$y^+$"); ax[1].legend(); ax[1].grid(alpha=.3)
        fig.tight_layout()
        print(f"Statistics over {n_stat} steps: u_tau = {utau:.4f}, Re_tau = {utau * h / nu:.1f}")

    # slice y+ ~ 15 (streaks) and an x-y plane
    jy = min(int(15 * nu / u_tau0 / dy), Ny // 2 - 1)
    fig, ax = plt.subplots(2, 1, figsize=(9, 7))
    im = ax[0].contourf(x, z, uc[:, jy, :] - uc[:, jy, :].mean(), levels=30, cmap="RdBu_r")
    fig.colorbar(im, ax=ax[0], label="u'"); ax[0].set_title(f"u' near the wall (y+ ~ 15), j={jy}")
    ax[0].set_xlabel("x"); ax[0].set_ylabel("z"); ax[0].set_aspect("equal")
    im = ax[1].contourf(x, y_c, uc[Nz // 2], levels=30, cmap="viridis")
    fig.colorbar(im, ax=ax[1], label="u"); ax[1].set_title("u, plane z = Lz/2")
    ax[1].set_xlabel("x"); ax[1].set_ylabel("y"); ax[1].set_aspect("equal")
    fig.tight_layout()
    plt.show()

    # ---------------- 2D visualisation on an x-y plane at fixed z ----------------
    ks = Nz // 2
    X, Y = np.meshgrid(x, y_c)
    U, V, W = uc[ks], vc[ks], wc[ks]
    speed = np.sqrt(U ** 2 + V ** 2 + W ** 2)

    # omega_z = dv/dx - du/dy ; x periodic (roll), y with the wall ghost value u_ghost = -u_first
    dvdx = (np.roll(V, -1, axis=1) - np.roll(V, 1, axis=1)) / (2.0 * dx)
    Up = np.vstack((-U[:1], U, -U[-1:]))
    dudy = (Up[2:] - Up[:-2]) / (2.0 * dy)
    omega_z = dvdx - dudy

    fig, ax = plt.subplots(figsize=(10, 5))
    cf = ax.contourf(X, Y, speed, levels=40, cmap="viridis")
    fig.colorbar(cf, ax=ax, label="Velocity magnitude |u|")
    ax.streamplot(x, y_c, U, V, color="white", density=1.5, linewidth=0.7, arrowsize=0.8)
    ax.set_xlabel("x");
    ax.set_ylabel("y")
    ax.set_title(f"Velocity magnitude and streamlines, z = {z[ks]:.3f}")
    ax.set_aspect("auto")
    fig.tight_layout()

    fig, ax = plt.subplots(figsize=(10, 5))
    vmax = np.max(np.abs(omega_z))
    cf = ax.contourf(X, Y, omega_z, levels=np.linspace(-vmax, vmax, 41), cmap="RdBu_r")
    fig.colorbar(cf, ax=ax, label=r"$\omega_z$")
    ax.set_xlabel("x");
    ax.set_ylabel("y")
    ax.set_title(f"Out-of-plane vorticity, z = {z[ks]:.3f}")
    fig.tight_layout()

    # mean streamwise profile (instantaneous, x-z average) and incompressibility error
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    ax[0].plot(uc.mean(axis=(0, 2)), y_c)
    ax[0].set_xlabel(r"$\langle u\rangle_{x,z}$");
    ax[0].set_ylabel("y")
    ax[0].set_title("Mean streamwise profile (instantaneous)")
    ax[1].semilogy(div_t, np.maximum(div_max, 1e-18))
    ax[1].set_xlabel("t");
    ax[1].set_ylabel(r"max $|\nabla\cdot u|$")
    ax[1].set_title("Incompressibility error")
    for a in ax:
        a.grid(alpha=.3)
    fig.tight_layout()
    plt.show()

