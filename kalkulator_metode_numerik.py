import math
import tkinter as tk
from tkinter import ttk, messagebox, scrolledtext

# --- matplotlib untuk grafik ---
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

# ============================================================
#  UTILITAS UMUM
# ============================================================

def parse_function(expr: str):
    """
    Mengubah string ekspresi menjadi fungsi Python f(x).
    Contoh: 'x**2 - 4*x + 3' atau 'math.sin(x) - x'
    """
    def f(x):
        return eval(expr, {"__builtins__": None, "math": math}, {"x": x})
    return f

def print_table_string(headers, rows):
    """
    Menghasilkan string tabel rapi untuk ditampilkan di Text widget.
    """
    if not rows:
        return "(tidak ada data)\n"
    col_widths = [len(h) for h in headers]
    for row in rows:
        for i, val in enumerate(row):
            col_widths[i] = max(col_widths[i], len(str(val)))
    line = "+".join("-" * (w + 2) for w in col_widths) + "\n"
    header_row = "|".join(" " + headers[i].ljust(col_widths[i]) + " " for i in range(len(headers))) + "\n"

    s = line + header_row + line
    for row in rows:
        s += "|".join(" " + str(row[i]).ljust(col_widths[i]) + " " for i in range(len(row))) + "\n"
    s += line
    return s

# ============================================================
#  METODE AKAR
# ============================================================

def bisection(f, a, b, tol, max_iter):
    rows = []
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        raise ValueError("f(a) dan f(b) harus beda tanda untuk Bisection")

    c_old = a
    for n in range(1, max_iter + 1):
        c = (a + b) / 2
        fc = f(c)
        error = abs(c - c_old)
        rows.append([n, a, b, c, fc, error])
        if abs(fc) < tol or error < tol:
            return c, rows
        if fa * fc < 0:
            b, fb = c, fc
        else:
            a, fa = c, fc
        c_old = c
    return c, rows

def regula_falsi(f, a, b, tol, max_iter):
    rows = []
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        raise ValueError("f(a) dan f(b) harus beda tanda untuk Regula Falsi")

    c_old = a
    for n in range(1, max_iter + 1):
        c = b - fb * (b - a) / (fb - fa)
        fc = f(c)
        error = abs(c - c_old)
        rows.append([n, a, b, c, fc, error])
        if abs(fc) < tol or error < tol:
            return c, rows
        if fa * fc < 0:
            b, fb = c, fc
        else:
            a, fa = c, fc
        c_old = c
    return c, rows

def newton_raphson(f, df, x0, tol, max_iter):
    rows = []
    x = x0
    for n in range(1, max_iter + 1):
        fx = f(x)
        dfx = df(x)
        if dfx == 0:
            raise ValueError("Turunan f'(x) = 0, metode Newton gagal.")
        x_new = x - fx / dfx
        error = abs(x_new - x)
        rows.append([n, x, fx, dfx, x_new, error])
        if abs(fx) < tol or error < tol:
            return x_new, rows
        x = x_new
    return x, rows


def secant(f, x0, x1, tol, max_iter):
    rows = []
    for n in range(1, max_iter + 1):
        f0, f1 = f(x0), f(x1)
        if (f1 - f0) == 0:
            raise ValueError("Pembagi nol di metode Secant.")
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        error = abs(x2 - x1)
        rows.append([n, x0, x1, f0, f1, x2, error])
        if abs(f1) < tol or error < tol:
            return x2, rows
        x0, x1 = x1, x2
    return x2, rows

# ============================================================
#  INTERPOLASI: NEWTON & LAGRANGE
# ============================================================

def newton_divided_diff(xs, ys):
    n = len(xs)
    coef = ys.copy()
    table = [coef.copy()]
    for j in range(1, n):
        for i in range(n-1, j-1, -1):
            coef[i] = (coef[i] - coef[i-1]) / (xs[i] - xs[i-j])
        table.append(coef.copy())
    return [coef[i] for i in range(n)], table

def newton_interpolate(xs, coef, x):
    n = len(xs)
    result = coef[0]
    prod = 1.0
    for i in range(1, n):
        prod *= (x - xs[i-1])
        result += coef[i] * prod
    return result

def lagrange_interpolate(xs, ys, x):
    n = len(xs)
    total = 0.0
    for i in range(n):
        Li = 1.0
        for j in range(n):
            if i != j:
                Li *= (x - xs[j]) / (xs[i] - xs[j])
        total += ys[i] * Li
    return total

# ============================================================
#  INTEGRASI NUMERIK
# ============================================================

def trapezoidal(f, a, b, n):
    h = (b - a) / n
    s = 0.5 * (f(a) + f(b))
    for i in range(1, n):
        s += f(a + i*h)
    return h * s

def simpson_13(f, a, b, n):
    if n % 2 == 1:
        raise ValueError("n harus genap untuk Simpson 1/3")
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        coef = 4 if i % 2 == 1 else 2
        s += coef * f(a + i*h)
    return h * s / 3

def simpson_38(f, a, b, n):
    if n % 3 != 0:
        raise ValueError("n harus kelipatan 3 untuk Simpson 3/8")
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        coef = 3 if i % 3 != 0 else 2
        s += coef * f(a + i*h)
    return 3 * h * s / 8

# ============================================================
#  DIFERENSIASI NUMERIK
# ============================================================

def diff_forward(f, x, h):
    return (f(x + h) - f(x)) / h

def diff_backward(f, x, h):
    return (f(x) - f(x - h)) / h

def diff_central(f, x, h):
    return (f(x + h) - f(x - h)) / (2*h)

# ============================================================
#  ODE: Euler, Heun, RK4
# ============================================================

def euler(f, x0, y0, h, n):
    rows = []
    x, y = x0, y0
    rows.append([0, x, y])
    for i in range(1, n+1):
        y = y + h * f(x, y)
        x = x + h
        rows.append([i, x, y])
    return rows

def heun(f, x0, y0, h, n):
    rows = []
    x, y = x0, y0
    rows.append([0, x, y])
    for i in range(1, n+1):
        k1 = f(x, y)
        y_pred = y + h * k1
        k2 = f(x + h, y_pred)
        y = y + h * 0.5 * (k1 + k2)
        x = x + h
        rows.append([i, x, y])
    return rows

def rk4(f, x0, y0, h, n):
    rows = []
    x, y = x0, y0
    rows.append([0, x, y])
    for i in range(1, n+1):
        k1 = f(x, y)
        k2 = f(x + 0.5*h, y + 0.5*h*k1)
        k3 = f(x + 0.5*h, y + 0.5*h*k2)
        k4 = f(x + h, y + h*k3)
        y = y + (h/6)*(k1 + 2*k2 + 2*k3 + k4)
        x = x + h
        rows.append([i, x, y])
    return rows

# ============================================================
#  SPL: Gauss, Gauss-Seidel
# ============================================================

def gauss_elimination(A, b):
    n = len(A)
    for i in range(n):
        max_row = max(range(i, n), key=lambda r: abs(A[r][i]))
        if i != max_row:
            A[i], A[max_row] = A[max_row], A[i]
            b[i], b[max_row] = b[max_row], b[i]
        for j in range(i+1, n):
            if A[i][i] == 0:
                raise ValueError("Pivot nol pada Gauss.")
            factor = A[j][i] / A[i][i]
            for k in range(i, n):
                A[j][k] -= factor * A[i][k]
            b[j] -= factor * b[i]
    x = [0.0]*n
    for i in range(n-1, -1, -1):
        s = sum(A[i][j]*x[j] for j in range(i+1, n))
        x[i] = (b[i] - s)/A[i][i]
    return x

def gauss_seidel(A, b, x0, tol, max_iter):
    n = len(A)
    x = x0[:]
    rows = []
    for k in range(1, max_iter+1):
        x_old = x[:]
        for i in range(n):
            s1 = sum(A[i][j]*x[j] for j in range(i))
            s2 = sum(A[i][j]*x_old[j] for j in range(i+1, n))
            x[i] = (b[i] - s1 - s2)/A[i][i]
        error = max(abs(x[i]-x_old[i]) for i in range(n))
        rows.append([k] + x + [error])
        if error < tol:
            return x, rows
    return x, rows

# ============================================================
#  GUI + GRAFIK
# ============================================================

class MetnumApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Kalkulator Metode Numerik")
        self.geometry("1000x700")

        # Canvas grafik per-tab (diinisialisasi None)
        self.canvas_root = None
        self.canvas_interp = None
        self.canvas_int = None
        self.canvas_diff = None
        self.canvas_ode = None

        notebook = ttk.Notebook(self)
        notebook.pack(fill="both", expand=True)

        self.tab_root = ttk.Frame(notebook)
        self.tab_interp = ttk.Frame(notebook)
        self.tab_integral = ttk.Frame(notebook)
        self.tab_diff = ttk.Frame(notebook)
        self.tab_ode = ttk.Frame(notebook)
        self.tab_spl = ttk.Frame(notebook)

        notebook.add(self.tab_root, text="Metode Akar")
        notebook.add(self.tab_interp, text="Interpolasi")
        notebook.add(self.tab_integral, text="Integrasi")
        notebook.add(self.tab_diff, text="Diferensiasi")
        notebook.add(self.tab_ode, text="ODE")
        notebook.add(self.tab_spl, text="SPL")

        self.build_root_tab()
        self.build_interp_tab()
        self.build_integral_tab()
        self.build_diff_tab()
        self.build_ode_tab()
        self.build_spl_tab()

    # ---------- utilitas grafik ----------
    def _clear_canvas(self, attr_name):
        canvas = getattr(self, attr_name, None)
        if canvas is not None:
            canvas.get_tk_widget().destroy()
            setattr(self, attr_name, None)

    # =======================================================
    #  TAB METODE AKAR
    # =======================================================

    def build_root_tab(self):
        frame_input = ttk.Frame(self.tab_root)
        frame_input.pack(side="top", fill="x", padx=10, pady=10)

        ttk.Label(frame_input, text="Metode:").grid(row=0, column=0, sticky="w")
        self.root_method = ttk.Combobox(
            frame_input,
            values=["Bisection", "Regula Falsi", "Newton-Raphson", "Secant"],
            state="readonly"
        )
        self.root_method.current(0)
        self.root_method.grid(row=0, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="f(x):").grid(row=1, column=0, sticky="w")
        self.entry_fx_root = ttk.Entry(frame_input, width=40)
        self.entry_fx_root.insert(0, "x**3 - x - 2")
        self.entry_fx_root.grid(row=1, column=1, columnspan=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="f'(x) (Newton):").grid(row=2, column=0, sticky="w")
        self.entry_dfx_root = ttk.Entry(frame_input, width=40)
        self.entry_dfx_root.insert(0, "3*x**2 - 1")
        self.entry_dfx_root.grid(row=2, column=1, columnspan=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="a:").grid(row=3, column=0, sticky="w")
        self.entry_a_root = ttk.Entry(frame_input, width=10)
        self.entry_a_root.insert(0, "1")
        self.entry_a_root.grid(row=3, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="b:").grid(row=3, column=2, sticky="w")
        self.entry_b_root = ttk.Entry(frame_input, width=10)
        self.entry_b_root.insert(0, "2")
        self.entry_b_root.grid(row=3, column=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="x0:").grid(row=4, column=0, sticky="w")
        self.entry_x0_root = ttk.Entry(frame_input, width=10)
        self.entry_x0_root.insert(0, "1")
        self.entry_x0_root.grid(row=4, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="x1 (Secant):").grid(row=4, column=2, sticky="w")
        self.entry_x1_root = ttk.Entry(frame_input, width=10)
        self.entry_x1_root.insert(0, "2")
        self.entry_x1_root.grid(row=4, column=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="Toleransi:").grid(row=5, column=0, sticky="w")
        self.entry_tol_root = ttk.Entry(frame_input, width=10)
        self.entry_tol_root.insert(0, "0.001")
        self.entry_tol_root.grid(row=5, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="Maks iterasi:").grid(row=5, column=2, sticky="w")
        self.entry_maxiter_root = ttk.Entry(frame_input, width=10)
        self.entry_maxiter_root.insert(0, "20")
        self.entry_maxiter_root.grid(row=5, column=3, sticky="w", padx=5, pady=2)

        btn_calc = ttk.Button(frame_input, text="Hitung", command=self.calculate_root)
        btn_calc.grid(row=6, column=0, columnspan=4, pady=5)

        # frame grafik
        self.plot_frame_root = ttk.Frame(self.tab_root)
        self.plot_frame_root.pack(fill="both", expand=False, padx=10, pady=5)

        # text output
        self.text_root_output = scrolledtext.ScrolledText(self.tab_root, wrap="none")
        self.text_root_output.pack(fill="both", expand=True, padx=10, pady=10)

    def calculate_root(self):
        try:
            fx_expr = self.entry_fx_root.get()
            f = parse_function(fx_expr)
            method = self.root_method.get()
            tol = float(self.entry_tol_root.get())
            max_iter = int(self.entry_maxiter_root.get())

            a = float(self.entry_a_root.get())
            b = float(self.entry_b_root.get())
            x0 = float(self.entry_x0_root.get())
            x1 = float(self.entry_x1_root.get())

            if method == "Bisection":
                root, rows = bisection(f, a, b, tol, max_iter)
                headers = ["n", "a", "b", "c", "f(c)", "error"]
                x_min, x_max = a, b
            elif method == "Regula Falsi":
                root, rows = regula_falsi(f, a, b, tol, max_iter)
                headers = ["n", "a", "b", "c", "f(c)", "error"]
                x_min, x_max = a, b
            elif method == "Newton-Raphson":
                dfx_expr = self.entry_dfx_root.get()
                df = parse_function(dfx_expr)
                root, rows = newton_raphson(f, df, x0, tol, max_iter)
                headers = ["n", "x", "f(x)", "f'(x)", "x_new", "error"]
                x_min, x_max = root - 5, root + 5
            elif method == "Secant":
                root, rows = secant(f, x0, x1, tol, max_iter)
                headers = ["n", "x0", "x1", "f(x0)", "f(x1)", "x2", "error"]
                x_min, x_max = min(x0, x1) - 2, max(x0, x1) + 2
            else:
                return

            output = f"Metode: {method}\nAkar hampiran ≈ {root}\n\n"
            output += print_table_string(headers, rows)

            self.text_root_output.delete("1.0", tk.END)
            self.text_root_output.insert(tk.END, output)

            # ---- plot ----
            self._clear_canvas("canvas_root")
            fig = Figure(figsize=(5, 3), dpi=100)
            ax = fig.add_subplot(111)

            xs = []
            ys = []
            steps = 200
            if x_min > x_max:
                x_min, x_max = x_max, x_min
            for i in range(steps + 1):
                x_val = x_min + (x_max - x_min) * i / steps
                xs.append(x_val)
                ys.append(f(x_val))

            ax.axhline(0, linewidth=1)
            ax.plot(xs, ys, label="f(x)")
            ax.plot(root, f(root), "ro", label="akar")
            ax.set_title("Grafik f(x) dan akar")
            ax.legend()
            ax.grid(True)

            self.canvas_root = FigureCanvasTkAgg(fig, master=self.plot_frame_root)
            self.canvas_root.draw()
            self.canvas_root.get_tk_widget().pack(fill="both", expand=True)

        except Exception as e:
            messagebox.showerror("Error", str(e))

    # =======================================================
    #  TAB INTERPOLASI
    # =======================================================

    def build_interp_tab(self):
        frame_input = ttk.Frame(self.tab_interp)
        frame_input.pack(side="top", fill="x", padx=10, pady=10)

        ttk.Label(frame_input, text="Metode:").grid(row=0, column=0, sticky="w")
        self.interp_method = ttk.Combobox(
            frame_input,
            values=["Newton", "Lagrange"],
            state="readonly"
        )
        self.interp_method.current(0)
        self.interp_method.grid(row=0, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="x data (dipisah koma):").grid(row=1, column=0, sticky="w")
        self.entry_xs_interp = ttk.Entry(frame_input, width=50)
        self.entry_xs_interp.insert(0, "0,1,2,3")
        self.entry_xs_interp.grid(row=1, column=1, columnspan=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="y data (dipisah koma):").grid(row=2, column=0, sticky="w")
        self.entry_ys_interp = ttk.Entry(frame_input, width=50)
        self.entry_ys_interp.insert(0, "1,2,0,5")
        self.entry_ys_interp.grid(row=2, column=1, columnspan=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="x yang dicari:").grid(row=3, column=0, sticky="w")
        self.entry_x_eval_interp = ttk.Entry(frame_input, width=10)
        self.entry_x_eval_interp.insert(0, "1.5")
        self.entry_x_eval_interp.grid(row=3, column=1, sticky="w", padx=5, pady=2)

        self.var_show_table_interp = tk.BooleanVar(value=True)
        chk = ttk.Checkbutton(
            frame_input,
            text="Tampilkan tabel Newton",
            variable=self.var_show_table_interp
        )
        chk.grid(row=3, column=2, columnspan=2, sticky="w")

        btn_calc = ttk.Button(frame_input, text="Hitung", command=self.calculate_interp)
        btn_calc.grid(row=4, column=0, columnspan=4, pady=5)

        self.plot_frame_interp = ttk.Frame(self.tab_interp)
        self.plot_frame_interp.pack(fill="both", expand=False, padx=10, pady=5)

        self.text_interp_output = scrolledtext.ScrolledText(self.tab_interp, wrap="none")
        self.text_interp_output.pack(fill="both", expand=True, padx=10, pady=10)

    def calculate_interp(self):
        try:
            xs = [float(v) for v in self.entry_xs_interp.get().split(",") if v.strip() != ""]
            ys = [float(v) for v in self.entry_ys_interp.get().split(",") if v.strip() != ""]
            if len(xs) != len(ys):
                raise ValueError("Jumlah x dan y harus sama.")
            x_eval = float(self.entry_x_eval_interp.get())
            method = self.interp_method.get()

            output = f"Metode: {method}\n"
            if method == "Newton":
                coef, table = newton_divided_diff(xs, ys)
                y_eval = newton_interpolate(xs, coef, x_eval)
                output += f"Hasil interpolasi di x = {x_eval} adalah ≈ {y_eval}\n\n"
                if self.var_show_table_interp.get():
                    headers = [f"c{i}" for i in range(len(xs))]
                    output += "Tabel Divided Difference:\n"
                    output += print_table_string(headers, table)
            else:
                y_eval = lagrange_interpolate(xs, ys, x_eval)
                output += f"Hasil interpolasi di x = {x_eval} adalah ≈ {y_eval}\n"

            self.text_interp_output.delete("1.0", tk.END)
            self.text_interp_output.insert(tk.END, output)

            # ---- grafik interpolasi ----
            self._clear_canvas("canvas_interp")
            fig = Figure(figsize=(5, 3), dpi=100)
            ax = fig.add_subplot(111)

            x_min, x_max = min(xs), max(xs)
            xs_plot = []
            ys_plot = []
            steps = 200
            for i in range(steps + 1):
                x_val = x_min + (x_max - x_min) * i / steps
                if method == "Newton":
                    y_val = newton_interpolate(xs, coef, x_val)
                else:
                    y_val = lagrange_interpolate(xs, ys, x_val)
                xs_plot.append(x_val)
                ys_plot.append(y_val)

            ax.plot(xs_plot, ys_plot, label="polinom interpolasi")
            ax.plot(xs, ys, "o", label="data")
            ax.plot(x_eval, y_eval, "rx", label="nilai interpolasi")
            ax.set_title("Grafik Interpolasi")
            ax.legend()
            ax.grid(True)

            self.canvas_interp = FigureCanvasTkAgg(fig, master=self.plot_frame_interp)
            self.canvas_interp.draw()
            self.canvas_interp.get_tk_widget().pack(fill="both", expand=True)

        except Exception as e:
            messagebox.showerror("Error", str(e))

    # =======================================================
    #  TAB INTEGRASI
    # =======================================================

    def build_integral_tab(self):
        frame_input = ttk.Frame(self.tab_integral)
        frame_input.pack(side="top", fill="x", padx=10, pady=10)

        ttk.Label(frame_input, text="Metode:").grid(row=0, column=0, sticky="w")
        self.int_method = ttk.Combobox(
            frame_input,
            values=["Trapesium", "Simpson 1/3", "Simpson 3/8"],
            state="readonly"
        )
        self.int_method.current(0)
        self.int_method.grid(row=0, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="f(x):").grid(row=1, column=0, sticky="w")
        self.entry_fx_int = ttk.Entry(frame_input, width=40)
        self.entry_fx_int.insert(0, "math.sin(x)")
        self.entry_fx_int.grid(row=1, column=1, columnspan=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="a:").grid(row=2, column=0, sticky="w")
        self.entry_a_int = ttk.Entry(frame_input, width=10)
        self.entry_a_int.insert(0, "0")
        self.entry_a_int.grid(row=2, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="b:").grid(row=2, column=2, sticky="w")
        self.entry_b_int = ttk.Entry(frame_input, width=10)
        self.entry_b_int.insert(0, "3.14159")
        self.entry_b_int.grid(row=2, column=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="n (subinterval):").grid(row=3, column=0, sticky="w")
        self.entry_n_int = ttk.Entry(frame_input, width=10)
        self.entry_n_int.insert(0, "10")
        self.entry_n_int.grid(row=3, column=1, sticky="w", padx=5, pady=2)

        btn_calc = ttk.Button(frame_input, text="Hitung", command=self.calculate_integral)
        btn_calc.grid(row=4, column=0, columnspan=4, pady=5)

        self.plot_frame_int = ttk.Frame(self.tab_integral)
        self.plot_frame_int.pack(fill="both", expand=False, padx=10, pady=5)

        self.text_int_output = scrolledtext.ScrolledText(self.tab_integral, wrap="word")
        self.text_int_output.pack(fill="both", expand=True, padx=10, pady=10)

    def calculate_integral(self):
        try:
            f = parse_function(self.entry_fx_int.get())
            a = float(self.entry_a_int.get())
            b = float(self.entry_b_int.get())
            n = int(self.entry_n_int.get())
            method = self.int_method.get()

            if method == "Trapesium":
                res = trapezoidal(f, a, b, n)
            elif method == "Simpson 1/3":
                res = simpson_13(f, a, b, n)
            elif method == "Simpson 3/8":
                res = simpson_38(f, a, b, n)
            else:
                return

            output = f"Metode: {method}\nIntegral hampiran ≈ {res}"
            self.text_int_output.delete("1.0", tk.END)
            self.text_int_output.insert(tk.END, output)

            # ---- grafik fungsi di [a,b] ----
            self._clear_canvas("canvas_int")
            fig = Figure(figsize=(5, 3), dpi=100)
            ax = fig.add_subplot(111)

            xs = []
            ys = []
            steps = 200
            for i in range(steps + 1):
                x_val = a + (b - a) * i / steps
                xs.append(x_val)
                ys.append(f(x_val))

            ax.plot(xs, ys, label="f(x)")
            ax.fill_between(xs, ys, alpha=0.2)
            ax.set_title(f"f(x) pada [{a}, {b}]")
            ax.grid(True)
            ax.legend()

            self.canvas_int = FigureCanvasTkAgg(fig, master=self.plot_frame_int)
            self.canvas_int.draw()
            self.canvas_int.get_tk_widget().pack(fill="both", expand=True)

        except Exception as e:
            messagebox.showerror("Error", str(e))

    # =======================================================
    #  TAB DIFERENSIASI
    # =======================================================

    def build_diff_tab(self):
        frame_input = ttk.Frame(self.tab_diff)
        frame_input.pack(side="top", fill="x", padx=10, pady=10)

        ttk.Label(frame_input, text="Metode:").grid(row=0, column=0, sticky="w")
        self.diff_method = ttk.Combobox(
            frame_input,
            values=["Forward", "Backward", "Central"],
            state="readonly"
        )
        self.diff_method.current(0)
        self.diff_method.grid(row=0, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="f(x):").grid(row=1, column=0, sticky="w")
        self.entry_fx_diff = ttk.Entry(frame_input, width=40)
        self.entry_fx_diff.insert(0, "x**2")
        self.entry_fx_diff.grid(row=1, column=1, columnspan=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="x:").grid(row=2, column=0, sticky="w")
        self.entry_x_diff = ttk.Entry(frame_input, width=10)
        self.entry_x_diff.insert(0, "1")
        self.entry_x_diff.grid(row=2, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="h (step):").grid(row=2, column=2, sticky="w")
        self.entry_h_diff = ttk.Entry(frame_input, width=10)
        self.entry_h_diff.insert(0, "0.01")
        self.entry_h_diff.grid(row=2, column=3, sticky="w", padx=5, pady=2)

        btn_calc = ttk.Button(frame_input, text="Hitung", command=self.calculate_diff)
        btn_calc.grid(row=3, column=0, columnspan=4, pady=5)

        self.plot_frame_diff = ttk.Frame(self.tab_diff)
        self.plot_frame_diff.pack(fill="both", expand=False, padx=10, pady=5)

        self.text_diff_output = scrolledtext.ScrolledText(self.tab_diff, wrap="word")
        self.text_diff_output.pack(fill="both", expand=True, padx=10, pady=10)

    def calculate_diff(self):
        try:
            f = parse_function(self.entry_fx_diff.get())
            x0 = float(self.entry_x_diff.get())
            h = float(self.entry_h_diff.get())
            method = self.diff_method.get()

            if method == "Forward":
                res = diff_forward(f, x0, h)
            elif method == "Backward":
                res = diff_backward(f, x0, h)
            else:
                res = diff_central(f, x0, h)

            output = f"Metode: {method}\nPerkiraan f'(x) di x = {x0} ≈ {res}"
            self.text_diff_output.delete("1.0", tk.END)
            self.text_diff_output.insert(tk.END, output)

            # ---- grafik fungsi + garis singgung ----
            self._clear_canvas("canvas_diff")
            fig = Figure(figsize=(5, 3), dpi=100)
            ax = fig.add_subplot(111)

            x_min = x0 - 5*h
            x_max = x0 + 5*h
            if x_min == x_max:
                x_min, x_max = x0 - 1, x0 + 1

            xs = []
            ys = []
            steps = 200
            for i in range(steps + 1):
                x_val = x_min + (x_max - x_min) * i / steps
                xs.append(x_val)
                ys.append(f(x_val))

            ax.plot(xs, ys, label="f(x)")
            y0 = f(x0)
            # garis singgung
            ys_tan = [y0 + res * (x - x0) for x in xs]
            ax.plot(xs, ys_tan, "--", label="garis singgung hampiran")
            ax.plot(x0, y0, "ro")
            ax.set_title("Diferensiasi numerik")
            ax.grid(True)
            ax.legend()

            self.canvas_diff = FigureCanvasTkAgg(fig, master=self.plot_frame_diff)
            self.canvas_diff.draw()
            self.canvas_diff.get_tk_widget().pack(fill="both", expand=True)

        except Exception as e:
            messagebox.showerror("Error", str(e))

    # =======================================================
    #  TAB ODE
    # =======================================================

    def build_ode_tab(self):
        frame_input = ttk.Frame(self.tab_ode)
        frame_input.pack(side="top", fill="x", padx=10, pady=10)

        ttk.Label(frame_input, text="Metode:").grid(row=0, column=0, sticky="w")
        self.ode_method = ttk.Combobox(
            frame_input,
            values=["Euler", "Heun", "Runge-Kutta 4"],
            state="readonly"
        )
        self.ode_method.current(0)
        self.ode_method.grid(row=0, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="f(x,y):").grid(row=1, column=0, sticky="w")
        self.entry_fxy_ode = ttk.Entry(frame_input, width=40)
        self.entry_fxy_ode.insert(0, "x + y")
        self.entry_fxy_ode.grid(row=1, column=1, columnspan=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="x0:").grid(row=2, column=0, sticky="w")
        self.entry_x0_ode = ttk.Entry(frame_input, width=10)
        self.entry_x0_ode.insert(0, "0")
        self.entry_x0_ode.grid(row=2, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="y0:").grid(row=2, column=2, sticky="w")
        self.entry_y0_ode = ttk.Entry(frame_input, width=10)
        self.entry_y0_ode.insert(0, "1")
        self.entry_y0_ode.grid(row=2, column=3, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="h (step):").grid(row=3, column=0, sticky="w")
        self.entry_h_ode = ttk.Entry(frame_input, width=10)
        self.entry_h_ode.insert(0, "0.1")
        self.entry_h_ode.grid(row=3, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="Jumlah langkah n:").grid(row=3, column=2, sticky="w")
        self.entry_n_ode = ttk.Entry(frame_input, width=10)
        self.entry_n_ode.insert(0, "10")
        self.entry_n_ode.grid(row=3, column=3, sticky="w", padx=5, pady=2)

        btn_calc = ttk.Button(frame_input, text="Hitung", command=self.calculate_ode)
        btn_calc.grid(row=4, column=0, columnspan=4, pady=5)

        self.plot_frame_ode = ttk.Frame(self.tab_ode)
        self.plot_frame_ode.pack(fill="both", expand=False, padx=10, pady=5)

        self.text_ode_output = scrolledtext.ScrolledText(self.tab_ode, wrap="none")
        self.text_ode_output.pack(fill="both", expand=True, padx=10, pady=10)

    def calculate_ode(self):
        try:
            fxy_expr = self.entry_fxy_ode.get()

            def f(x, y):
                return eval(fxy_expr, {"__builtins__": None, "math": math}, {"x": x, "y": y})

            x0 = float(self.entry_x0_ode.get())
            y0 = float(self.entry_y0_ode.get())
            h = float(self.entry_h_ode.get())
            n = int(self.entry_n_ode.get())
            method = self.ode_method.get()

            if method == "Euler":
                rows = euler(f, x0, y0, h, n)
            elif method == "Heun":
                rows = heun(f, x0, y0, h, n)
            elif method == "Runge-Kutta 4":
                rows = rk4(f, x0, y0, h, n)
            else:
                return

            headers = ["i", "x_i", "y_i"]
            output = f"Metode: {method}\n\n"
            output += print_table_string(headers, rows)

            self.text_ode_output.delete("1.0", tk.END)
            self.text_ode_output.insert(tk.END, output)

            # ---- grafik solusi y(x) ----
            self._clear_canvas("canvas_ode")
            fig = Figure(figsize=(5, 3), dpi=100)
            ax = fig.add_subplot(111)

            xs = [r[1] for r in rows]
            ys = [r[2] for r in rows]

            ax.plot(xs, ys, "o-", label="solusi hampiran")
            ax.set_title("Solusi ODE (y terhadap x)")
            ax.grid(True)
            ax.legend()

            self.canvas_ode = FigureCanvasTkAgg(fig, master=self.plot_frame_ode)
            self.canvas_ode.draw()
            self.canvas_ode.get_tk_widget().pack(fill="both", expand=True)

        except Exception as e:
            messagebox.showerror("Error", str(e))

    # =======================================================
    #  TAB SPL
    # =======================================================

    def build_spl_tab(self):
        frame_input = ttk.Frame(self.tab_spl)
        frame_input.pack(side="top", fill="x", padx=10, pady=10)

        ttk.Label(frame_input, text="Metode:").grid(row=0, column=0, sticky="w")
        self.spl_method = ttk.Combobox(
            frame_input,
            values=["Gauss", "Gauss-Seidel"],
            state="readonly"
        )
        self.spl_method.current(0)
        self.spl_method.grid(row=0, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="n (ordo matriks):").grid(row=1, column=0, sticky="w")
        self.entry_n_spl = ttk.Entry(frame_input, width=10)
        self.entry_n_spl.insert(0, "3")
        self.entry_n_spl.grid(row=1, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="Masukkan A dan b:\nformat: a11 a12 ... a1n | b1").grid(
            row=2, column=0, columnspan=4, sticky="w", pady=5
        )

        self.text_spl_input = scrolledtext.ScrolledText(self.tab_spl, height=10)
        self.text_spl_input.pack(fill="x", padx=10)

        ttk.Label(frame_input, text="Toleransi (iteratif):").grid(row=3, column=0, sticky="w")
        self.entry_tol_spl = ttk.Entry(frame_input, width=10)
        self.entry_tol_spl.insert(0, "0.001")
        self.entry_tol_spl.grid(row=3, column=1, sticky="w", padx=5, pady=2)

        ttk.Label(frame_input, text="Maks iterasi (iteratif):").grid(row=3, column=2, sticky="w")
        self.entry_maxiter_spl = ttk.Entry(frame_input, width=10)
        self.entry_maxiter_spl.insert(0, "25")
        self.entry_maxiter_spl.grid(row=3, column=3, sticky="w", padx=5, pady=2)

        btn_calc = ttk.Button(frame_input, text="Hitung", command=self.calculate_spl)
        btn_calc.grid(row=4, column=0, columnspan=4, pady=5)

        self.text_spl_output = scrolledtext.ScrolledText(self.tab_spl, wrap="none")
        self.text_spl_output.pack(fill="both", expand=True, padx=10, pady=10)

    def calculate_spl(self):
        try:
            n = int(self.entry_n_spl.get())
            lines = self.text_spl_input.get("1.0", tk.END).strip().splitlines()
            if len(lines) != n:
                raise ValueError(f"Harus ada {n} baris persamaan.")

            A = []
            b = []
            for line in lines:
                if "|" not in line:
                    raise ValueError("Gunakan tanda '|' untuk memisahkan A dan b.")
                left, right = line.split("|")
                row = list(map(float, left.split()))
                if len(row) != n:
                    raise ValueError("Jumlah koefisien di satu baris harus = n.")
                A.append(row)
                b.append(float(right))

            method = self.spl_method.get()
            if method == "Gauss":
                x = gauss_elimination([r[:] for r in A], b[:])
                output = f"Solusi (Gauss): {x}"
            else:
                tol = float(self.entry_tol_spl.get())
                max_iter = int(self.entry_maxiter_spl.get())
                x0 = [0.0]*n
                x, rows = gauss_seidel(A, b, x0, tol, max_iter)
                headers = ["k"] + [f"x{i+1}" for i in range(n)] + ["error"]
                output = f"Solusi (Gauss-Seidel): {x}\n\n"
                output += print_table_string(headers, rows)

            self.text_spl_output.delete("1.0", tk.END)
            self.text_spl_output.insert(tk.END, output)

        except Exception as e:
            messagebox.showerror("Error", str(e))


# ============================================================
#  JALANKAN APLIKASI
# ============================================================

if __name__ == "__main__":
    app = MetnumApp()
    app.mainloop()
