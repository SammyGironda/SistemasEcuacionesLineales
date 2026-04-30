import time

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st


def lu_factorization(A):
    A = A.astype(float).copy()
    n = A.shape[0]
    L = np.eye(n)
    U = A.copy()
    P = np.eye(n)

    for k in range(n - 1):
        pivot = np.argmax(np.abs(U[k:, k])) + k
        if np.isclose(U[pivot, k], 0.0):
            raise ValueError("Pivot cero en factorizacion LU.")
        if pivot != k:
            U[[k, pivot], :] = U[[pivot, k], :]
            P[[k, pivot], :] = P[[pivot, k], :]
            if k > 0:
                L[[k, pivot], :k] = L[[pivot, k], :k]

        for j in range(k + 1, n):
            L[j, k] = U[j, k] / U[k, k]
            U[j, k:] = U[j, k:] - L[j, k] * U[k, k:]
            U[j, k] = 0.0

    return P, L, U


def forward_substitution(L, b):
    n = L.shape[0]
    y = np.zeros(n, dtype=float)
    for i in range(n):
        y[i] = b[i] - np.dot(L[i, :i], y[:i])
    return y


def back_substitution(U, y):
    n = U.shape[0]
    x = np.zeros(n, dtype=float)
    for i in range(n - 1, -1, -1):
        if np.isclose(U[i, i], 0.0):
            raise ValueError("Pivot cero en sustitucion hacia atras.")
        x[i] = (y[i] - np.dot(U[i, i + 1 :], x[i + 1 :])) / U[i, i]
    return x


def solve_lu(A, b):
    P, L, U = lu_factorization(A)
    Pb = P @ b
    y = forward_substitution(L, Pb)
    x = back_substitution(U, y)
    return x


def jacobi(A, b, tol=1e-6, max_iter=500, x0=None):
    n = A.shape[0]
    x = np.zeros(n, dtype=float) if x0 is None else x0.astype(float).copy()
    D = np.diag(A)
    if np.any(np.isclose(D, 0.0)):
        raise ValueError("La diagonal contiene ceros. Jacobi no es aplicable.")
    R = A - np.diagflat(D)
    errors = []
    for _ in range(max_iter):
        x_new = (b - R @ x) / D
        res = b - A @ x_new
        err = np.linalg.norm(res, ord=np.inf)
        errors.append(err)
        if err < tol:
            return x_new, errors
        x = x_new
    return x, errors


def gauss_seidel(A, b, tol=1e-6, max_iter=500, x0=None):
    n = A.shape[0]
    x = np.zeros(n, dtype=float) if x0 is None else x0.astype(float).copy()
    if np.any(np.isclose(np.diag(A), 0.0)):
        raise ValueError("La diagonal contiene ceros. Gauss-Seidel no es aplicable.")
    errors = []
    for _ in range(max_iter):
        x_old = x.copy()
        for i in range(n):
            sigma1 = np.dot(A[i, :i], x[:i])
            sigma2 = np.dot(A[i, i + 1 :], x_old[i + 1 :])
            x[i] = (b[i] - sigma1 - sigma2) / A[i, i]
        res = b - A @ x
        err = np.linalg.norm(res, ord=np.inf)
        errors.append(err)
        if err < tol:
            return x, errors
    return x, errors


def sor(A, b, omega=1.0, tol=1e-6, max_iter=500, x0=None):
    n = A.shape[0]
    x = np.zeros(n, dtype=float) if x0 is None else x0.astype(float).copy()
    if np.any(np.isclose(np.diag(A), 0.0)):
        raise ValueError("La diagonal contiene ceros. SOR no es aplicable.")
    if omega <= 0.0 or omega >= 2.0:
        raise ValueError("El factor de relajacion debe estar en (0, 2).")
    errors = []
    for _ in range(max_iter):
        x_old = x.copy()
        for i in range(n):
            sigma1 = np.dot(A[i, :i], x[:i])
            sigma2 = np.dot(A[i, i + 1 :], x_old[i + 1 :])
            x_gs = (b[i] - sigma1 - sigma2) / A[i, i]
            x[i] = (1.0 - omega) * x_old[i] + omega * x_gs
        res = b - A @ x
        err = np.linalg.norm(res, ord=np.inf)
        errors.append(err)
        if err < tol:
            return x, errors
    return x, errors


def gcp_sunagua(A, b, tol=1e-6, max_iter=500):
    if not np.allclose(A, A.T, atol=1e-10):
        raise ValueError("GCP requiere una matriz simetrica.")
    try:
        np.linalg.cholesky(A)
    except np.linalg.LinAlgError as exc:
        raise ValueError("GCP requiere una matriz definida positiva.") from exc

    diag = np.diag(A)
    if np.any(diag <= 0.0):
        raise ValueError("GCP requiere diagonal positiva.")

    C = np.diag(1.0 / np.sqrt(diag))
    A_t = C @ A @ C
    b_t = C @ b

    y = np.zeros_like(b_t)
    r = b_t - A_t @ y
    p = r.copy()
    rr = np.dot(r, r)
    errors = []

    for _ in range(max_iter):
        Ap = A_t @ p
        denom = np.dot(p, Ap)
        if np.isclose(denom, 0.0):
            break
        alpha = rr / denom
        y = y + alpha * p
        r = r - alpha * Ap
        x = C @ y
        res = b - A @ x
        err = np.linalg.norm(res, ord=np.inf)
        errors.append(err)
        if err < tol:
            return x, errors
        rr_new = np.dot(r, r)
        if np.isclose(rr, 0.0):
            break
        beta = rr_new / rr
        p = r + beta * p
        rr = rr_new
    x = C @ y
    return x, errors


def format_solution(x):
    if x is None:
        return "N/A"
    return "[" + ", ".join(f"{val:.6g}" for val in x) + "]"


def build_plane_surface(A_row, b_val, x_range, y_range):
    a, b, c = A_row
    X, Y = np.meshgrid(x_range, y_range)
    if np.isclose(c, 0.0):
        return None
    Z = (b_val - a * X - b * Y) / c
    return X, Y, Z


SCENARIOS = {
    "Ideal": {
        "A": np.array([[4, -1, -1], [-1, 4, -1], [-1, -1, 4]], dtype=float),
        "b": np.array([10, 10, 10], dtype=float),
    },
    "Estres": {
        "A": np.array(
            [[4000, -1000, -1000], [-1000, 4000, -1000], [-1000, -1000, 4000]],
            dtype=float,
        ),
        "b": np.array([10000, 10000, 10000], dtype=float),
    },
    "Mal Condicionado": {
        "A": np.array([[10, 9.99, 1], [9.99, 10, 1], [1, 1, 10]], dtype=float),
        "b": np.array([20.99, 20.99, 12.0], dtype=float),
    },
}


def load_case(case_name):
    data = SCENARIOS[case_name]
    A = data["A"]
    b = data["b"]
    for i in range(3):
        for j in range(3):
            st.session_state[f"a_{i}_{j}"] = float(A[i, j])
        st.session_state[f"b_{i}"] = float(b[i])


st.set_page_config(page_title="Sistema de Optimizacion de Trafico", layout="wide")
st.title("Sistema de Optimizacion de Trafico en Redes - Metodos Numericos")

st.markdown(
    """
**Contexto**
- Las variables $x_1, x_2, x_3$ representan flujo de trafico en Gbps en tres routers criticos.
- El numero de condicion mide la sensibilidad del sistema: valores altos implican que pequenos cambios
  en los datos pueden generar grandes variaciones en la solucion, afectando el rendimiento del enrutamiento.
"""
)

with st.sidebar:
    st.header("Configuracion")
    if "case" not in st.session_state:
        st.session_state.case = "Ideal"
        load_case("Ideal")

    def on_case_change():
        case = st.session_state.case
        if case != "Manual":
            load_case(case)

    st.selectbox(
        "Selector de escenarios",
        ["Ideal", "Estres", "Mal Condicionado", "Manual"],
        key="case",
        on_change=on_case_change,
    )

    tol = st.number_input("Tolerancia", min_value=1e-12, max_value=1e-2, value=1e-6, format="%.1e")
    max_iter = st.number_input("Maximo de iteraciones", min_value=1, max_value=5000, value=500)
    omega = st.number_input("Factor de relajacion (omega)", min_value=0.1, max_value=1.9, value=1.15)
    methods = st.multiselect(
        "Metodos a ejecutar",
        ["LU", "Jacobi", "Gauss-Seidel", "SOR", "GCP"],
        default=["LU", "Jacobi", "Gauss-Seidel", "SOR", "GCP"],
    )

st.subheader("Matriz A y vector b")
col_a1, col_a2, col_a3, col_b = st.columns([1, 1, 1, 1])
with col_a1:
    st.markdown("**A (col 1)**")
    for i in range(3):
        st.number_input("", key=f"a_{i}_0", format="%.6f")
with col_a2:
    st.markdown("**A (col 2)**")
    for i in range(3):
        st.number_input("", key=f"a_{i}_1", format="%.6f")
with col_a3:
    st.markdown("**A (col 3)**")
    for i in range(3):
        st.number_input("", key=f"a_{i}_2", format="%.6f")
with col_b:
    st.markdown("**b**")
    for i in range(3):
        st.number_input("", key=f"b_{i}", format="%.6f")

A = np.array([[st.session_state[f"a_{i}_{j}"] for j in range(3)] for i in range(3)], dtype=float)
b = np.array([st.session_state[f"b_{i}"] for i in range(3)], dtype=float)

cond_number = float(np.linalg.cond(A)) if np.linalg.matrix_rank(A) == 3 else np.inf
st.markdown(f"**Numero de condicion estimado (norma 2):** `{cond_number:.4g}`")

results = []
error_histories = {}
warnings = []

if "LU" in methods:
    try:
        start = time.perf_counter()
        x_lu = solve_lu(A, b)
        elapsed = time.perf_counter() - start
        results.append({
            "Metodo": "LU",
            "Solucion": format_solution(x_lu),
            "Iteraciones": 1,
            "Tiempo (s)": elapsed,
        })
    except ValueError as exc:
        warnings.append(f"LU: {exc}")
        results.append({
            "Metodo": "LU",
            "Solucion": "N/A",
            "Iteraciones": "-",
            "Tiempo (s)": 0.0,
        })

if "Jacobi" in methods:
    try:
        start = time.perf_counter()
        x_jacobi, err_jacobi = jacobi(A, b, tol=tol, max_iter=int(max_iter))
        elapsed = time.perf_counter() - start
        error_histories["Jacobi"] = err_jacobi
        results.append({
            "Metodo": "Jacobi",
            "Solucion": format_solution(x_jacobi),
            "Iteraciones": len(err_jacobi),
            "Tiempo (s)": elapsed,
        })
    except ValueError as exc:
        warnings.append(f"Jacobi: {exc}")

if "Gauss-Seidel" in methods:
    try:
        start = time.perf_counter()
        x_gs, err_gs = gauss_seidel(A, b, tol=tol, max_iter=int(max_iter))
        elapsed = time.perf_counter() - start
        error_histories["Gauss-Seidel"] = err_gs
        results.append({
            "Metodo": "Gauss-Seidel",
            "Solucion": format_solution(x_gs),
            "Iteraciones": len(err_gs),
            "Tiempo (s)": elapsed,
        })
    except ValueError as exc:
        warnings.append(f"Gauss-Seidel: {exc}")

if "SOR" in methods:
    try:
        start = time.perf_counter()
        x_sor, err_sor = sor(A, b, omega=omega, tol=tol, max_iter=int(max_iter))
        elapsed = time.perf_counter() - start
        error_histories["SOR"] = err_sor
        results.append({
            "Metodo": "SOR",
            "Solucion": format_solution(x_sor),
            "Iteraciones": len(err_sor),
            "Tiempo (s)": elapsed,
        })
    except ValueError as exc:
        warnings.append(f"SOR: {exc}")

if "GCP" in methods:
    try:
        start = time.perf_counter()
        x_gcp, err_gcp = gcp_sunagua(A, b, tol=tol, max_iter=int(max_iter))
        elapsed = time.perf_counter() - start
        error_histories["GCP"] = err_gcp
        results.append({
            "Metodo": "GCP",
            "Solucion": format_solution(x_gcp),
            "Iteraciones": len(err_gcp),
            "Tiempo (s)": elapsed,
        })
    except ValueError as exc:
        warnings.append(f"GCP: {exc}")

if warnings:
    st.warning("\n".join(warnings))

st.subheader("Grafico de convergencia")
if error_histories:
    fig_conv = go.Figure()
    for name, errors in error_histories.items():
        fig_conv.add_trace(
            go.Scatter(
                x=list(range(1, len(errors) + 1)),
                y=errors,
                mode="lines+markers",
                name=name,
            )
        )
    fig_conv.update_layout(
        xaxis_title="Iteracion",
        yaxis_title="||b - Ax|| (norma inf)",
        height=400,
    )
    fig_conv.update_yaxes(type="log")
    st.plotly_chart(fig_conv, use_container_width=True)
else:
    st.info("Selecciona al menos un metodo iterativo para ver la convergencia.")

st.subheader("Visualizacion geometrica 3D")
try:
    x_vis = solve_lu(A, b)
except Exception:
    x_vis = np.zeros(3, dtype=float)

span = max(1.0, float(np.max(np.abs(x_vis))))
if cond_number > 1e3:
    span *= 5.0
else:
    span *= 2.5

x_range = np.linspace(x_vis[0] - span, x_vis[0] + span, 40)
y_range = np.linspace(x_vis[1] - span, x_vis[1] + span, 40)

fig_planes = go.Figure()
colors = ["rgba(0, 124, 204, 0.5)", "rgba(44, 160, 101, 0.5)", "rgba(219, 64, 82, 0.5)"]
for idx in range(3):
    surface = build_plane_surface(A[idx], b[idx], x_range, y_range)
    if surface is None:
        continue
    X, Y, Z = surface
    fig_planes.add_trace(
        go.Surface(x=X, y=Y, z=Z, showscale=False, opacity=0.6, name=f"Plano {idx + 1}")
    )

fig_planes.add_trace(
    go.Scatter3d(
        x=[x_vis[0]],
        y=[x_vis[1]],
        z=[x_vis[2]],
        mode="markers",
        marker=dict(size=6, color="black"),
        name="Interseccion",
    )
)
fig_planes.update_layout(
    scene=dict(xaxis_title="x1", yaxis_title="x2", zaxis_title="x3"),
    height=500,
)
st.plotly_chart(fig_planes, use_container_width=True)

st.subheader("Tabla comparativa")
if results:
    df = pd.DataFrame(results)
    st.dataframe(df, use_container_width=True)
else:
    st.info("No hay resultados para mostrar.")
