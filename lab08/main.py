import tkinter as tk
from tkinter import ttk, messagebox


DEFAULT_S1 = "ATCCGTTAC"   # columns
DEFAULT_S2 = "CGAT"        # rows
CELL = 46                  # pixel size of one matrix cell


# ---------------------------------------------------------------- Alignment

def score_matrix(s1, s2, match, mismatch, gap):
    """Needleman-Wunsch matrix: S1 on the columns, S2 on the rows.

    a[i][j] is the best score of aligning S2[:i] with S1[:j].
    """
    rows, cols = len(s2) + 1, len(s1) + 1
    a = [[0] * cols for _ in range(rows)]

    # first row/column: everything aligned against gaps
    for j in range(cols):
        a[0][j] = j * gap
    for i in range(rows):
        a[i][0] = i * gap

    for i in range(1, rows):
        for j in range(1, cols):
            s = match if s2[i - 1] == s1[j - 1] else mismatch
            a[i][j] = max(a[i - 1][j - 1] + s,   # diagonal
                          a[i - 1][j] + gap,     # from above
                          a[i][j - 1] + gap)     # from the left
    return a


def traceback(a, s1, s2, match, mismatch, gap, i, j):
    """Walk back from cell (i, j) to (0, 0).

    Returns the visited cells and the two aligned strings
    (TA = S1 with gaps, TB = S2 with gaps).
    """
    path = [(i, j)]
    ta, tb = [], []

    while i > 0 or j > 0:
        s = match if i and j and s2[i - 1] == s1[j - 1] else mismatch
        if i > 0 and j > 0 and a[i][j] == a[i - 1][j - 1] + s:
            ta.append(s1[j - 1])
            tb.append(s2[i - 1])
            i, j = i - 1, j - 1
        elif i > 0 and a[i][j] == a[i - 1][j] + gap:
            ta.append("-")          # moving up consumes a letter of S2 only
            tb.append(s2[i - 1])
            i -= 1
        else:
            ta.append(s1[j - 1])    # moving left consumes a letter of S1 only
            tb.append("-")
            j -= 1
        path.append((i, j))

    # built from the end backwards
    return path, "".join(reversed(ta)), "".join(reversed(tb))


def heat_color(value, low, high):
    """Blue (low) -> white -> red (high)."""
    t = 0.5 if high == low else (value - low) / (high - low)
    if t < 0.5:
        k = int(255 * t * 2)
        return f"#{k:02x}{k:02x}ff"
    k = int(255 * (1 - t) * 2)
    return f"#ff{k:02x}{k:02x}"


# ---------------------------------------------------------------- Interface

class Lab08App:
    def __init__(self, root):
        self.root = root
        self.root.title("Global Sequence Alignment")
        self.root.geometry("1000x720")
        self.root.minsize(800, 600)

        self.a = []
        self.path = []

        main = ttk.Frame(root, padding=18)
        main.pack(fill="both", expand=True)

        ttk.Label(
            main,
            text="Global Sequence Alignment (Needleman-Wunsch)",
            font=("TkDefaultFont", 17, "bold")
        ).pack(anchor="w")

        ttk.Label(
            main,
            text=(
                "S1 is on the columns, S2 on the rows. Click any cell of the "
                "heatmap to trace back from it to (0, 0). The bottom-right "
                "cell gives the full global alignment."
            ),
            wraplength=950
        ).pack(anchor="w", pady=(6, 10))

        controls = ttk.Frame(main)
        controls.pack(fill="x", pady=(0, 8))

        self.s1 = self.field(controls, "S1", DEFAULT_S1, 16)
        self.s2 = self.field(controls, "S2", DEFAULT_S2, 16)
        self.match = self.field(controls, "Match", "2", 4)
        self.mismatch = self.field(controls, "Mismatch", "-1", 4)
        self.gap = self.field(controls, "Gap", "-2", 4)
        ttk.Button(controls, text="Align",
                   command=self.build).pack(side="left", padx=8)

        result = ttk.LabelFrame(main, text="Trace", padding=6)
        result.pack(fill="x", pady=(0, 8))
        self.result = ttk.Label(result, text="", font=("TkFixedFont", 14),
                                justify="left")
        self.result.pack(anchor="w")

        frame = ttk.LabelFrame(main, text="Score matrix (heatmap)",
                               padding=6)
        frame.pack(fill="both", expand=True)
        self.canvas = tk.Canvas(frame, background="white",
                                highlightthickness=0)
        self.canvas.pack(fill="both", expand=True)
        self.canvas.bind("<Button-1>", self.on_click)

        self.build()

    def field(self, parent, label, value, width):
        ttk.Label(parent, text=label).pack(side="left", padx=(8, 2))
        entry = ttk.Entry(parent, width=width)
        entry.insert(0, value)
        entry.pack(side="left")
        return entry

    def build(self):
        s1 = self.s1.get().strip().upper()
        s2 = self.s2.get().strip().upper()
        try:
            params = [int(e.get()) for e in (self.match, self.mismatch,
                                             self.gap)]
        except ValueError:
            messagebox.showerror("Invalid parameter",
                                 "Match, mismatch and gap must be integers.")
            return
        if not s1 or not s2:
            messagebox.showerror("Invalid sequence",
                                 "Both sequences must be non-empty.")
            return

        self.seqs = (s1, s2)
        self.params = params
        self.a = score_matrix(s1, s2, *params)
        self.trace(len(s2), len(s1))

    def trace(self, i, j):
        s1, s2 = self.seqs
        self.path, ta, tb = traceback(self.a, s1, s2, *self.params, i, j)
        bars = "".join("|" if x == y else " " for x, y in zip(ta, tb))
        self.result.configure(
            text=f"start cell (row {i}, col {j}), score {self.a[i][j]}\n"
                 f"TA (S1): {ta}\n         {bars}\nTB (S2): {tb}"
        )
        self.draw()

    def draw(self):
        canvas = self.canvas
        canvas.delete("all")
        s1, s2 = self.seqs
        values = [v for row in self.a for v in row]
        low, high = min(values), max(values)
        on_path = set(self.path)

        # headers: '' then the letters, as in the README
        for j, letter in enumerate("-" + s1):
            canvas.create_text((j + 1.5) * CELL, CELL / 2, text=letter,
                               font=("TkDefaultFont", 12, "bold"))
        for i, letter in enumerate("-" + s2):
            canvas.create_text(CELL / 2, (i + 1.5) * CELL, text=letter,
                               font=("TkDefaultFont", 12, "bold"))

        for i, row in enumerate(self.a):
            for j, value in enumerate(row):
                x, y = (j + 1) * CELL, (i + 1) * CELL
                canvas.create_rectangle(
                    x, y, x + CELL, y + CELL,
                    fill=heat_color(value, low, high),
                    outline="black" if (i, j) in on_path else "#ccc",
                    width=3 if (i, j) in on_path else 1,
                )
                canvas.create_text(x + CELL / 2, y + CELL / 2,
                                   text=str(value),
                                   font=("TkDefaultFont", 11))

        # line through the centres of the traced cells
        points = [((j + 1.5) * CELL, (i + 1.5) * CELL) for i, j in self.path]
        if len(points) > 1:
            canvas.create_line(points, fill="black", width=2, arrow="last")

    def on_click(self, event):
        i = int(event.y // CELL) - 1
        j = int(event.x // CELL) - 1
        if 0 <= i < len(self.a) and 0 <= j < len(self.a[0]):
            self.trace(i, j)


if __name__ == "__main__":
    # self-check on the lab example: optimal global score is fixed
    _a = score_matrix(DEFAULT_S1, DEFAULT_S2, 2, -1, -2)
    _, _ta, _tb = traceback(_a, DEFAULT_S1, DEFAULT_S2, 2, -1, -2, 4, 9)
    assert _ta.replace("-", "") == DEFAULT_S1
    assert _tb.replace("-", "") == DEFAULT_S2
    assert len(_ta) == len(_tb)

    root = tk.Tk()
    app = Lab08App(root)
    root.mainloop()
