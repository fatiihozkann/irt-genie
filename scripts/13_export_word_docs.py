#!/usr/bin/env python3
"""Parse verified IRT-GENIE LaTeX/BibTeX sources into rich structured JSON for Word (.docx) export."""

from __future__ import annotations

import json
import os
import re
import struct
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

PAPER_DIR = Path("/Users/fatihozkan/.gemini/antigravity/scratch/irt-genie/paper")
FIG_DIR = PAPER_DIR / "figures"

GREEK_MAP = {
    "theta": "θ", "Theta": "Θ",
    "lambda": "λ", "Lambda": "Λ",
    "tau": "τ",
    "rho": "ρ",
    "alpha": "α",
    "beta": "β",
    "gamma": "γ", "Gamma": "Γ",
    "delta": "δ", "Delta": "Δ",
    "mu": "μ",
    "sigma": "σ", "Sigma": "Σ",
    "phi": "φ", "Phi": "Φ",
    "psi": "ψ", "Psi": "Ψ",
    "omega": "ω", "Omega": "Ω",
    "varepsilon": "ε", "epsilon": "ε",
    "eta": "η",
    "ell": "ℓ",
    "pi": "π", "Pi": "Π",
}

SYMBOL_MAP = {
    "le": "≤", "leq": "≤",
    "ge": "≥", "geq": "≥",
    "neq": "≠", "ne": "≠",
    "approx": "≈",
    "sim": "∼",
    "in": "∈",
    "notin": "∉",
    "subseteq": "⊆", "subset": "⊂",
    "times": "×",
    "cdot": "·",
    "pm": "±",
    "mp": "∓",
    "to": "→", "rightarrow": "→", "leftarrow": "←",
    "perp": "⊥",
    "infty": "∞",
    "sum": "∑",
    "prod": "∏",
    "int": "∫",
    "partial": "∂",
    "nabla": "∇",
    "forall": "∀",
    "exists": "∃",
    "dots": "…", "ldots": "…", "cdots": "⋯",
    "mid": "|",
    "gg": "≫", "ll": "≪",
    "equiv": "≡",
    "bmod": " mod ",
    "exp": "exp",
    "log": "log",
    "min": "min",
    "max": "max",
    "Pr": "Pr",
    "diff": "diff",
    "textbackslash": "\\",
    "lvert": "|", "rvert": "|", "lVert": "‖", "rVert": "‖",
    "|": "‖",
    "bigl": "", "bigr": "", "Bigl": "", "Bigr": "",
    "left": "", "right": "",
    "quad": "   ", "qquad": "     ",
    ",": "\u2009", ";": " ", "!": "", " ": " ",
}

CAL_MAP = {
    "C": "𝒞", "I": "ℐ", "N": "𝒩", "Q": "𝒬", "R": "ℝ", "S": "𝒮",
}

BB_MAP = {
    "R": "ℝ", "I": "𝕀", "N": "ℕ", "E": "𝔼",
}

ACCENT_MAP = {
    ('"', "a"): "ä", ('"', "o"): "ö", ('"', "u"): "ü",
    ('"', "A"): "Ä", ('"', "O"): "Ö", ('"', "U"): "Ü",
    ("'", "a"): "á", ("'", "e"): "é", ("'", "i"): "í", ("'", "o"): "ó", ("'", "u"): "ú",
    ("'", "E"): "É", ("'", "O"): "Ó",
    ("`", "a"): "à", ("`", "e"): "è",
    ("~", "n"): "ñ", ("~", "N"): "Ñ",
    ("^", "e"): "ê", ("c", "c"): "ç",
}


def png_size(path: Path) -> Tuple[int, int]:
    with open(path, "rb") as f:
        hdr = f.read(24)
    if hdr[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"Not PNG: {path}")
    w, h = struct.unpack(">II", hdr[16:24])
    return int(w), int(h)


def read_braced(s: str, pos: int) -> Tuple[str, int]:
    """Read {...} starting at s[pos] == '{', returning (inner, next_pos)."""
    assert pos < len(s) and s[pos] == "{"
    depth = 0
    start = pos + 1
    i = pos
    while i < len(s):
        ch = s[i]
        if ch == "\\" and i + 1 < len(s):
            i += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return s[start:i], i + 1
        i += 1
    return s[start:], len(s)


def read_bracketed(s: str, pos: int) -> Tuple[Optional[str], int]:
    """Read optional [...] starting at s[pos]."""
    while pos < len(s) and s[pos].isspace():
        pos += 1
    if pos >= len(s) or s[pos] != "[":
        return None, pos
    depth = 0
    start = pos + 1
    i = pos
    while i < len(s):
        ch = s[i]
        if ch == "[":
            depth += 1
        elif ch == "]":
            depth -= 1
            if depth == 0:
                return s[start:i], i + 1
        i += 1
    return s[start:], len(s)


def decode_accents(s: str) -> str:
    # Handle {\cmd{ch}} or \cmd{ch} or {\"o}
    for cmd in ['"', "'", "`", "~", "^", "c"]:
        pat1 = re.compile(r"\{\\" + re.escape(cmd) + r"\s*\{?([A-Za-z])\}?\}")
        s = pat1.sub(lambda m: ACCENT_MAP.get((cmd, m.group(1)), m.group(1)), s)
        pat2 = re.compile(r"\\" + re.escape(cmd) + r"\{([A-Za-z])\}")
        s = pat2.sub(lambda m: ACCENT_MAP.get((cmd, m.group(1)), m.group(1)), s)
    return s


def parse_aux_labels(aux_path: Path) -> Dict[str, str]:
    labels: Dict[str, str] = {}
    if not aux_path.exists():
        return labels
    txt = aux_path.read_text(encoding="utf-8", errors="ignore")
    i = 0
    while True:
        idx = txt.find(r"\newlabel{", i)
        if idx == -1:
            break
        key, p = read_braced(txt, idx + len(r"\newlabel"))
        val_outer, p = read_braced(txt, p)
        if val_outer.startswith("{"):
            num, _ = read_braced(val_outer, 0)
            labels[key] = num
        i = p
    return labels


def parse_bbl(bbl_path: Path) -> Tuple[Dict[str, str], List[List[Dict[str, Any]]]]:
    if not bbl_path.exists():
        return {}, []
    txt = bbl_path.read_text(encoding="utf-8", errors="ignore")
    # Remove bibliography wrapper
    txt = re.sub(r"\\begin\{thebibliography\}\{[^}]*\}", "", txt)
    txt = re.sub(r"\\end\{thebibliography\}", "", txt)
    short_map: Dict[str, str] = {}
    entries: List[List[Dict[str, Any]]] = []

    pos = 0
    while True:
        m = re.search(r"\\bibitem", txt[pos:])
        if not m:
            break
        cur = pos + m.end()
        short, cur = read_bracketed(txt, cur)
        while cur < len(txt) and txt[cur].isspace():
            cur += 1
        key, cur = read_braced(txt, cur)
        nxt = txt.find(r"\bibitem", cur)
        body = txt[cur:] if nxt == -1 else txt[cur:nxt]
        pos = len(txt) if nxt == -1 else nxt

        if short:
            short_clean = decode_accents(short).replace("~", " ").replace("{", "").replace("}", "")
            short_map[key] = short_clean.strip()

        body = body.replace(r"\newblock", " ")
        body = re.sub(r"\s+", " ", body).strip()
        runs = parse_inline(body, {}, {})
        entries.append(runs)
    return short_map, entries


def format_citation(cmd: str, opt1: Optional[str], opt2: Optional[str], keys_raw: str, short_map: Dict[str, str]) -> str:
    keys = [k.strip() for k in keys_raw.split(",") if k.strip()]
    resolved = [short_map.get(k, k) for k in keys]
    pre = ""
    post = ""
    if opt1 is not None and opt2 is not None:
        pre, post = opt1.strip(), opt2.strip()
    elif opt1 is not None:
        post = opt1.strip()

    if cmd == "citet":
        # "Author et al., 2026a" -> "Author et al. (2026a)"
        parts = []
        for sc in resolved:
            if "," in sc:
                auth, yr = sc.rsplit(",", 1)
                parts.append(f"{auth.strip()} ({yr.strip()})")
            else:
                parts.append(sc)
        out = "; ".join(parts)
        return out
    elif cmd == "citealp":
        inner = "; ".join(resolved)
        if pre:
            inner = f"{pre} {inner}"
        if post:
            inner = f"{inner}, {post}"
        return inner
    else:  # citep / cite
        inner = "; ".join(resolved)
        if pre:
            inner = f"{pre} {inner}"
        if post:
            inner = f"{inner}, {post}"
        return f"({inner})"


def apply_combining(base: str, comb: str) -> str:
    if not base:
        return base
    # Place combining mark on first letter
    if len(base) == 1:
        return base + comb
    return base[0] + comb + base[1:]


def math_to_runs(math_str: str, base_style: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Convert a LaTeX math expression into rich text runs preserving sub/sup cleanly."""
    s = math_str.strip()
    s = s.replace(r"\allowbreak", "")
    runs: List[Dict[str, Any]] = []

    def emit(txt: str, sub: bool = False, sup: bool = False, bold: bool = False, italic: bool = False):
        if not txt:
            return
        r = {
            "text": txt,
            "bold": bold or base_style.get("bold", False),
            "italic": italic,
            "code": base_style.get("code", False),
            "sub": sub or base_style.get("sub", False),
            "sup": sup or base_style.get("sup", False),
        }
        if runs and all(runs[-1][k] == r[k] for k in ("bold", "italic", "code", "sub", "sup")):
            runs[-1]["text"] += r["text"]
        else:
            runs.append(r)

    def parse_math_atom(src: str, pos: int) -> Tuple[str, int, bool]:
        """Parse one braced or single token as plain Unicode string; returns (str, next_pos, was_bold)."""
        while pos < len(src) and src[pos] == " ":
            pos += 1
        if pos >= len(src):
            return "", pos, False
        if src[pos] == "{":
            inner, np = read_braced(src, pos)
            sub_runs = math_to_runs(inner, {"bold": False, "italic": False, "code": False, "sub": False, "sup": False})
            txt = "".join(x["text"] for x in sub_runs)
            is_b = any(x["bold"] for x in sub_runs)
            return txt, np, is_b
        if src[pos] == "\\":
            m = re.match(r"\\([A-Za-z]+|[^A-Za-z\s])", src[pos:])
            if m:
                tok = m.group(1)
                np = pos + len(m.group(0))
                if tok in GREEK_MAP:
                    return GREEK_MAP[tok], np, False
                if tok in SYMBOL_MAP:
                    return SYMBOL_MAP[tok], np, False
                if tok in ("mathrm", "text", "textbf", "mathbf", "mathcal", "mathbb", "hat", "widehat", "bar", "tilde"):
                    arg, np2, ab = parse_math_atom(src, np)
                    if tok in ("hat", "widehat"):
                        return apply_combining(arg, "\u0302"), np2, ab
                    if tok == "bar":
                        return apply_combining(arg, "\u0304"), np2, ab
                    if tok == "tilde":
                        return apply_combining(arg, "\u0303"), np2, ab
                    if tok in ("textbf", "mathbf"):
                        return arg, np2, True
                    if tok == "mathcal":
                        return "".join(CAL_MAP.get(c, c) for c in arg), np2, False
                    if tok == "mathbb":
                        return "".join(BB_MAP.get(c, c) for c in arg), np2, False
                    return arg, np2, False
                return tok, np, False
        return src[pos], pos + 1, False

    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "{":
            inner, i = read_braced(s, i)
            for rr in math_to_runs(inner, base_style):
                emit(rr["text"], rr["sub"], rr["sup"], rr["bold"], rr["italic"])
            continue
        if ch == "\\":
            m = re.match(r"\\([A-Za-z]+|[^A-Za-z\s])", s[i:])
            if not m:
                i += 1
                continue
            cmd = m.group(1)
            i += len(m.group(0))
            if cmd == "frac":
                num_s, i, _ = parse_math_atom(s, i)
                den_s, i, _ = parse_math_atom(s, i)
                if len(num_s) > 1 or any(op in num_s for op in "+- "):
                    num_s = f"({num_s})"
                if len(den_s) > 1 or any(op in den_s for op in "+- "):
                    den_s = f"({den_s})"
                emit(f"{num_s}/{den_s}")
                continue
            if cmd == "sqrt":
                arg_s, i, _ = parse_math_atom(s, i)
                emit(f"√({arg_s})" if len(arg_s) > 1 else f"√{arg_s}")
                continue
            if cmd in ("hat", "widehat", "bar", "tilde"):
                arg_s, i, is_b = parse_math_atom(s, i)
                comb = "\u0304" if cmd == "bar" else ("\u0303" if cmd == "tilde" else "\u0302")
                emit(apply_combining(arg_s, comb), bold=is_b, italic=(len(arg_s) == 1 and arg_s.isalpha() and not is_b))
                continue
            if cmd in ("text", "mathrm", "operatorname"):
                while i < len(s) and s[i] == " ":
                    i += 1
                if i < len(s) and s[i] == "{":
                    inner, i = read_braced(s, i)
                    for rr in parse_inline(inner, {}, {}, base_style):
                        emit(rr["text"], rr["sub"], rr["sup"], rr["bold"], rr["italic"])
                else:
                    arg_s, i, _ = parse_math_atom(s, i)
                    emit(arg_s)
                continue
            if cmd in ("mathbf", "boldsymbol", "textbf"):
                arg_s, i, _ = parse_math_atom(s, i)
                emit(arg_s, bold=True)
                continue
            if cmd == "mathcal":
                arg_s, i, _ = parse_math_atom(s, i)
                emit("".join(CAL_MAP.get(c, c) for c in arg_s))
                continue
            if cmd == "mathbb":
                arg_s, i, _ = parse_math_atom(s, i)
                emit("".join(BB_MAP.get(c, c) for c in arg_s))
                continue
            if cmd == "overline":
                arg_s, i, is_b = parse_math_atom(s, i)
                emit(apply_combining(arg_s, "\u0304"), bold=is_b)
                continue
            if cmd in GREEK_MAP:
                emit(GREEK_MAP[cmd])
                continue
            if cmd in SYMBOL_MAP:
                val = SYMBOL_MAP[cmd]
                if val:
                    emit(val)
                continue
            # Clean brace spacing etc.
            if cmd in ("{", "}"):
                emit(cmd)
                continue
            if cmd == "\\":
                emit("\n")
                continue
            emit(cmd)
            continue

        if ch in ("_", "^"):
            is_sub = (ch == "_")
            i += 1
            while i < len(s) and s[i] == " ":
                i += 1
            if i < len(s) and s[i] == "{":
                inner, i = read_braced(s, i)
                sub_st = dict(base_style)
                sub_st["sub"] = is_sub
                sub_st["sup"] = not is_sub
                for rr in math_to_runs(inner, sub_st):
                    emit(rr["text"], sub=is_sub, sup=not is_sub, bold=rr["bold"], italic=rr["italic"])
            else:
                arg_s, i, is_b = parse_math_atom(s, i)
                emit(arg_s, sub=is_sub, sup=not is_sub, bold=is_b)
            continue

        if ch == "&":
            emit("   ")
            i += 1
            continue
        if ch == "~":
            emit(" ")
            i += 1
            continue
        if ch in "+-=<>" and not (ch in "+-" and (i == 0 or s[i - 1] in "({[,=<>^_ ")):
            if ch == "-":
                emit(" − ")
            elif ch == "+":
                emit(" + ")
            elif ch == "=":
                emit(" = ")
            else:
                emit(f" {ch} ")
            i += 1
            continue
        if ch == "'":
            emit("′")
            i += 1
            continue

        # Italicize single Latin variable letters inside math (a, b, j, m, etc.) except digits/punct
        if ch.isalpha():
            # Check if part of a function name followed by ( or letters? No, math variables are usually single letters or spaced
            j = i
            while j < len(s) and s[j].isalpha():
                j += 1
            word = s[i:j]
            if len(word) <= 2:
                emit(word, italic=True)
            else:
                emit(word, italic=False)
            i = j
            continue

        emit(ch)
        i += 1

    # Collapse whitespace cleanly
    for r in runs:
        r["text"] = re.sub(r" {2,}", " ", r["text"])
    return [r for r in runs if r["text"]]


def parse_inline(
    s: str,
    short_map: Dict[str, str],
    labels: Dict[str, str],
    style: Optional[Dict[str, Any]] = None,
    footnotes_out: Optional[List[List[Dict[str, Any]]]] = None,
    fn_counter: Optional[List[int]] = None,
) -> List[Dict[str, Any]]:
    if style is None:
        style = {"bold": False, "italic": False, "code": False, "sub": False, "sup": False}

    s = decode_accents(s)
    runs: List[Dict[str, Any]] = []

    def emit_run(txt: str, st: Dict[str, Any]):
        if not txt:
            return
        r = {
            "text": txt,
            "bold": st["bold"],
            "italic": st["italic"],
            "code": st["code"],
            "sub": st["sub"],
            "sup": st["sup"],
        }
        if runs and all(runs[-1][k] == r[k] for k in ("bold", "italic", "code", "sub", "sup")):
            runs[-1]["text"] += r["text"]
        else:
            runs.append(r)

    i = 0
    n = len(s)
    while i < n:
        ch = s[i]

        # Math mode $...$
        if ch == "$":
            j = i + 1
            while j < n:
                if s[j] == "\\" and j + 1 < n:
                    j += 2
                    continue
                if s[j] == "$":
                    break
                j += 1
            math_inner = s[i + 1:j]
            for mr in math_to_runs(math_inner, style):
                emit_run(mr["text"], mr)
            i = j + 1
            continue

        # Braced group {\em ...} or {text}
        if ch == "{":
            inner, i = read_braced(s, i)
            sub_style = dict(style)
            stripped = inner.lstrip()
            for decl, k in [(r"\em", "italic"), (r"\itshape", "italic"), (r"\it", "italic"), (r"\bfseries", "bold"), (r"\bf", "bold"), (r"\ttfamily", "code")]:
                if stripped.startswith(decl) and (len(stripped) == len(decl) or not stripped[len(decl)].isalpha()):
                    sub_style[k] = True
                    inner = stripped[len(decl):].lstrip()
                    break
            for rr in parse_inline(inner, short_map, labels, sub_style, footnotes_out, fn_counter):
                emit_run(rr["text"], rr)
            continue

        if ch == "\\":
            if i + 1 < n and not s[i + 1].isalpha():
                esc = s[i + 1]
                i += 2
                if esc == "\\":
                    emit_run("\n" if style.get("keep_nl") else " ", style)
                elif esc in (" ", ",", "/", "@", "!"):
                    emit_run(" " if esc == " " else "", style)
                elif esc == "-":
                    pass
                else:
                    emit_run(esc, style)
                continue

            m = re.match(r"\\([A-Za-z]+)\*?", s[i:])
            if not m:
                i += 1
                continue
            cmd = m.group(1)
            i += len(m.group(0))

            if cmd in ("allowbreak", "noindent", "centering", "small", "footnotesize", "scriptsize", "normalsize", "par", "newblock"):
                continue
            if cmd in ("vspace", "hspace"):
                if i < n and s[i] == "{":
                    _, i = read_braced(s, i)
                continue
            if cmd == "texorpdfstring":
                if i < n and s[i] == "{":
                    a1, i = read_braced(s, i)
                    if i < n and s[i] == "{":
                        _, i = read_braced(s, i)
                    for rr in parse_inline(a1, short_map, labels, style):
                        emit_run(rr["text"], rr)
                continue
            if cmd in ("textbf", "textit", "emph", "texttt", "underline"):
                if i < n and s[i] == "{":
                    inner, i = read_braced(s, i)
                    sub_st = dict(style)
                    if cmd == "textbf":
                        sub_st["bold"] = True
                    elif cmd in ("textit", "emph"):
                        sub_st["italic"] = True
                    elif cmd == "texttt":
                        sub_st["code"] = True
                    for rr in parse_inline(inner, short_map, labels, sub_st, footnotes_out, fn_counter):
                        emit_run(rr["text"], rr)
                continue
            if cmd == "footnote":
                if i < n and s[i] == "{":
                    inner, i = read_braced(s, i)
                    if fn_counter is None:
                        fn_num = 1
                    else:
                        fn_counter[0] += 1
                        fn_num = fn_counter[0]
                    fn_st = dict(style)
                    fn_st["sup"] = True
                    emit_run(str(fn_num), fn_st)
                    if footnotes_out is not None:
                        fn_head = [{"text": f"Footnote {fn_num}. ", "bold": False, "italic": True, "code": False, "sub": False, "sup": False}]
                        fn_body = parse_inline(inner, short_map, labels)
                        footnotes_out.append(fn_head + fn_body)
                continue
            if cmd == "url":
                if i < n and s[i] == "{":
                    inner, i = read_braced(s, i)
                    sub_st = dict(style)
                    sub_st["code"] = True
                    emit_run(inner, sub_st)
                continue
            if cmd in ("citep", "citet", "citealp", "cite"):
                opt1, i = read_bracketed(s, i)
                opt2, i = read_bracketed(s, i)
                while i < n and s[i].isspace():
                    i += 1
                if i < n and s[i] == "{":
                    keys_raw, i = read_braced(s, i)
                    emit_run(format_citation(cmd, opt1, opt2, keys_raw, short_map), style)
                continue
            if cmd in ("ref", "eqref"):
                while i < n and s[i].isspace():
                    i += 1
                if i < n and s[i] == "{":
                    k, i = read_braced(s, i)
                    num = labels.get(k.strip(), f"[{k}]")
                    emit_run(f"({num})" if cmd == "eqref" else num, style)
                continue
            if cmd == "textbackslash":
                emit_run("\\", style)
                continue
            if cmd == "textasciitilde":
                emit_run("~", style)
                continue
            continue

        # Normal text punctuation & quotes
        if s.startswith("---", i):
            emit_run("—", style)
            i += 3
            continue
        if s.startswith("--", i):
            emit_run("–", style)
            i += 2
            continue
        if s.startswith("``", i):
            emit_run("“", style)
            i += 2
            continue
        if s.startswith("''", i):
            emit_run("”", style)
            i += 2
            continue
        if ch == "`":
            emit_run("‘", style)
            i += 1
            continue
        if ch == "~":
            emit_run(" ", style)
            i += 1
            continue

        # Unmatched closing brace guard so loop always advances
        if ch == "}":
            i += 1
            continue

        # Collect plain chunk until next special char
        j = i
        while j < n and s[j] not in "$\\{}~`" and not s.startswith("--", j) and not s.startswith("''", j):
            j += 1
        if j == i:
            j = i + 1
        chunk = s[i:j]
        emit_run(chunk, style)
        i = j

    # Clean repeated spaces at run boundaries (preserving explicit newlines if keep_nl)
    out = []
    for r in runs:
        t = re.sub(r"[ \t\r]+", " ", r["text"]) if style.get("keep_nl") else re.sub(r"[ \t\r\n]+", " ", r["text"])
        if t:
            r["text"] = t
            out.append(r)
    if out:
        out[0]["text"] = out[0]["text"].lstrip()
        out[-1]["text"] = out[-1]["text"].rstrip()
    return [r for r in out if r["text"]]


def split_latex_table_row(row_str: str) -> List[str]:
    """Split a tabular row on unescaped '&' outside braces."""
    cells = []
    cur = []
    depth = 0
    i = 0
    while i < len(row_str):
        ch = row_str[i]
        if ch == "\\" and i + 1 < len(row_str):
            cur.append(row_str[i:i + 2])
            i += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth = max(0, depth - 1)
        elif ch == "&" and depth == 0:
            cells.append("".join(cur).strip())
            cur = []
            i += 1
            continue
        cur.append(ch)
        i += 1
    cells.append("".join(cur).strip())
    return cells


def parse_table_block(block: str, tab_num: int, short_map: Dict[str, str], labels: Dict[str, str]) -> Dict[str, Any]:
    # Caption
    cap_runs: List[Dict[str, Any]] = [{"text": f"Table {tab_num}. ", "bold": True, "italic": False, "code": False, "sub": False, "sup": False}]
    m_cap = re.search(r"\\caption\s*\{", block)
    if m_cap:
        cap_raw, _ = read_braced(block, m_cap.end() - 1)
        cap_runs.extend(parse_inline(cap_raw, short_map, labels))

    # Note
    note_runs: Optional[List[Dict[str, Any]]] = None
    m_note = re.search(r"\{\\footnotesize\s*\\textit\{Note\.\}", block)
    if m_note:
        start_brace = block.rfind("{", 0, m_note.start() + 2)
        note_raw, _ = read_braced(block, start_brace)
        note_runs = parse_inline(note_raw, short_map, labels)

    # Tabular body (use balanced read_braced so p{0.52\textwidth} colspecs don't break)
    m_tab = re.search(r"\\begin\{tabular\}(?:\[[^\]]*\])?\s*\{", block)
    tab_body = ""
    if m_tab:
        _, body_start = read_braced(block, m_tab.end() - 1)
        end_tab = block.find(r"\end{tabular}", body_start)
        if end_tab != -1:
            tab_body = block[body_start:end_tab]
    tab_body = re.sub(r"\\(toprule|midrule|bottomrule)\b", "", tab_body)
    tab_body = re.sub(r"\\cmidrule\{[^}]*\}", "", tab_body)

    # Split rows by \\
    raw_rows = re.split(r"\\\\", tab_body)
    raw_rows = [r.strip() for r in raw_rows if r.strip()]

    headers: List[List[Dict[str, Any]]] = []
    rows_out: List[List[Dict[str, Any]]] = []
    pending_multirow: Dict[int, Tuple[int, List[Dict[str, Any]]]] = {}

    for r_idx, r_str in enumerate(raw_rows):
        cells = split_latex_table_row(r_str)
        parsed_row: List[Dict[str, Any]] = []
        col_cursor = 0
        for cell_raw in cells:
            while col_cursor in pending_multirow:
                rem, mr_runs = pending_multirow[col_cursor]
                parsed_row.append({"runs": mr_runs, "colspan": 1, "bold": False})
                if rem > 1:
                    pending_multirow[col_cursor] = (rem - 1, mr_runs)
                else:
                    del pending_multirow[col_cursor]
                col_cursor += 1

            # Check \multicolumn{k}{align}{inner}
            mc_m = re.match(r"\\multicolumn\{(\d+)\}\{[^}]*\}\s*\{", cell_raw)
            if mc_m:
                cspan = int(mc_m.group(1))
                inner, _ = read_braced(cell_raw, mc_m.end() - 1)
                runs = parse_inline(inner, short_map, labels)
                parsed_row.append({"runs": runs, "colspan": cspan, "bold": False})
                col_cursor += cspan
                continue

            # Check \multirow{k}{width}{inner}
            mr_m = re.match(r"\\multirow\{(\d+)\}\{[^}]*\}\s*\{", cell_raw)
            if mr_m:
                rspan = int(mr_m.group(1))
                inner, _ = read_braced(cell_raw, mr_m.end() - 1)
                runs = parse_inline(inner, short_map, labels)
                parsed_row.append({"runs": runs, "colspan": 1, "bold": False})
                if rspan > 1:
                    pending_multirow[col_cursor] = (rspan - 1, runs)
                col_cursor += 1
                continue

            # Regular cell (when pending multirow exists at col 0, check if cell_raw is blank filler)
            runs = parse_inline(cell_raw, short_map, labels)
            parsed_row.append({"runs": runs, "colspan": 1, "bold": any(rr["bold"] for rr in runs)})
            col_cursor += 1

        if r_idx == 0:
            headers = [c["runs"] for c in parsed_row]
        else:
            # Handle empty leading cell in multirow rows if pending_multirow was skipped
            # Actually in our LaTeX tables, continuation lines start with `& ...`, so cells[0] == ""!
            # When cells[0] == "" and col 0 has pending_multirow, pending_multirow ran at col_cursor=0 THEN pushed "" at col 1!
            # Clean fix: if cells[0] == "" and parsed_row has 1 extra col matching pending, handle empty cell cleanly BEFORE pending check!
            rows_out.append(parsed_row)

    # Re-parse cleanly handling leading `&` continuation rows with pending multirow accurately:
    rows_clean: List[List[Dict[str, Any]]] = []
    pending_mr: Dict[int, Tuple[int, List[Dict[str, Any]]]] = {}
    ncols = len(headers)
    for r_idx, r_str in enumerate(raw_rows):
        if r_idx == 0:
            continue
        cells = split_latex_table_row(r_str)
        row_cells: List[Dict[str, Any]] = []
        c_pos = 0
        for raw_c in cells:
            if raw_c == "" and c_pos in pending_mr:
                rem, mr_runs = pending_mr[c_pos]
                row_cells.append({"runs": mr_runs, "colspan": 1})
                if rem > 1:
                    pending_mr[c_pos] = (rem - 1, mr_runs)
                else:
                    del pending_mr[c_pos]
                c_pos += 1
                continue
            mc_m = re.match(r"\\multicolumn\{(\d+)\}\{[^}]*\}\s*\{", raw_c)
            if mc_m:
                cspan = int(mc_m.group(1))
                inner, _ = read_braced(raw_c, mc_m.end() - 1)
                row_cells.append({"runs": parse_inline(inner, short_map, labels), "colspan": cspan})
                c_pos += cspan
                continue
            mr_m = re.match(r"\\multirow\{(\d+)\}\{[^}]*\}\s*\{", raw_c)
            if mr_m:
                rspan = int(mr_m.group(1))
                inner, _ = read_braced(raw_c, mr_m.end() - 1)
                runs = parse_inline(inner, short_map, labels)
                row_cells.append({"runs": runs, "colspan": 1})
                if rspan > 1:
                    pending_mr[c_pos] = (rspan - 1, runs)
                c_pos += 1
                continue
            row_cells.append({"runs": parse_inline(raw_c, short_map, labels), "colspan": 1})
            c_pos += 1
        # Pad short rows if needed
        while sum(x["colspan"] for x in row_cells) < ncols:
            row_cells.append({"runs": [], "colspan": 1})
        rows_clean.append(row_cells)

    return {
        "type": "table",
        "num": tab_num,
        "caption": cap_runs,
        "headers": headers,
        "rows": rows_clean,
        "note": note_runs,
    }


def parse_figure_block(block: str, fig_num: int, short_map: Dict[str, str], labels: Dict[str, str]) -> Dict[str, Any]:
    m_inc = re.search(r"\\includegraphics(?:\[[^\]]*\])?\s*\{([^}]+)\}", block)
    img_name = Path(m_inc.group(1)).stem + ".png" if m_inc else ""
    img_path = FIG_DIR / img_name
    w_px, h_px = png_size(img_path)
    width_in = 6.3
    height_in = round(width_in * (h_px / w_px), 3)

    cap_runs: List[Dict[str, Any]] = [{"text": f"Figure {fig_num}. ", "bold": True, "italic": False, "code": False, "sub": False, "sup": False}]
    m_cap = re.search(r"\\caption\s*\{", block)
    if m_cap:
        cap_raw, _ = read_braced(block, m_cap.end() - 1)
        cap_runs.extend(parse_inline(cap_raw, short_map, labels))

    return {
        "type": "figure",
        "num": fig_num,
        "path": str(img_path),
        "width_in": width_in,
        "height_in": height_in,
        "caption": cap_runs,
    }


def parse_latex_document(tex_path: Path, is_cover: bool = False) -> Dict[str, Any]:
    raw = tex_path.read_text(encoding="utf-8")
    # Strip LaTeX % comments (unescaped %) cleanly line by line outside lstlisting
    lines = []
    in_lst = False
    for ln in raw.splitlines():
        if r"\begin{lstlisting}" in ln:
            in_lst = True
        if in_lst:
            lines.append(ln)
            if r"\end{lstlisting}" in ln:
                in_lst = False
            continue
        # Remove unescaped % comment
        out_chars = []
        i = 0
        while i < len(ln):
            if ln[i] == "\\" and i + 1 < len(ln):
                out_chars.append(ln[i:i + 2])
                i += 2
                continue
            if ln[i] == "%":
                break
            out_chars.append(ln[i])
            i += 1
        lines.append("".join(out_chars))
    tex = "\n".join(lines)

    aux_path = tex_path.with_suffix(".aux")
    bbl_path = tex_path.with_suffix(".bbl")
    labels = parse_aux_labels(aux_path)
    short_map, bbl_entries = parse_bbl(bbl_path)

    doc: Dict[str, Any] = {
        "is_cover": is_cover,
        "title": [],
        "author_lines": [],
        "abstract": [],
        "keywords": [],
        "blocks": [],
        "references": bbl_entries,
    }

    if not is_cover:
        m_title = re.search(r"\\title\s*\{", tex)
        if m_title:
            t_raw, _ = read_braced(tex, m_title.end() - 1)
            doc["title"] = parse_inline(t_raw, short_map, labels)
        m_auth = re.search(r"\\author\s*\{", tex)
        if m_auth:
            a_raw, _ = read_braced(tex, m_auth.end() - 1)
            for al in re.split(r"\\\\", a_raw):
                al_clean = al.strip()
                if al_clean:
                    doc["author_lines"].append(parse_inline(al_clean, short_map, labels))

    # Extract body between \begin{document} and \end{document}
    m_doc = re.search(r"\\begin\{document\}(.*?)\\end\{document\}", tex, flags=re.S)
    body = m_doc.group(1) if m_doc else tex
    body = body.replace(r"\maketitle", "")
    body = re.sub(r"\\bibliography\{[^}]+\}", "", body)

    if not is_cover:
        m_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", body, flags=re.S)
        if m_abs:
            doc["abstract"] = parse_inline(m_abs.group(1).strip(), short_map, labels)
            body = body[:m_abs.start()] + body[m_abs.end():]
        m_kw = re.search(r"\\noindent\\textbf\{Keywords:\}([^\n]+)", body)
        if m_kw:
            doc["keywords"] = parse_inline(m_kw.group(1).strip(), short_map, labels)
            body = body[:m_kw.start()] + body[m_kw.end():]

    # Tokenize body sequentially into environments & paragraphs
    sec_num = 0
    subsec_num = 0
    eq_num = 0
    tab_num = 0
    fig_num = 0
    lst_num = 0
    fn_counter = [0]

    def push_paragraph(p_txt: str):
        p_txt = p_txt.strip()
        if not p_txt:
            return
        # Handle \paragraph{Title.}
        m_p = re.match(r"\\paragraph\{([^}]+)\}\s*(.*)", p_txt, flags=re.S)
        if m_p:
            head = parse_inline(r"\textbf{" + m_p.group(1).strip() + "} ", short_map, labels)
            fns: List[List[Dict[str, Any]]] = []
            rest = parse_inline(m_p.group(2).strip(), short_map, labels, None, fns, fn_counter)
            doc["blocks"].append({"type": "paragraph", "runs": head + rest, "noindent": True})
            for fn_runs in fns:
                doc["blocks"].append({"type": "footnote", "runs": fn_runs})
            return
        noindent = p_txt.startswith(r"\noindent")
        st_p = {"bold": False, "italic": False, "code": False, "sub": False, "sup": False, "keep_nl": is_cover}
        fns2: List[List[Dict[str, Any]]] = []
        runs = parse_inline(p_txt, short_map, labels, st_p, fns2, fn_counter)
        if runs:
            doc["blocks"].append({"type": "paragraph", "runs": runs, "noindent": noindent})
        for fn_runs in fns2:
            doc["blocks"].append({"type": "footnote", "runs": fn_runs})

    # Parse body linearly by finding earliest structural block/heading
    pattern = re.compile(
        r"(\\section\*?\s*\{|\\subsection\*?\s*\{|"
        r"\\begin\{table\}|\\begin\{figure\}|\\begin\{equation\}|\\begin\{align\}|\\\[|"
        r"\\begin\{enumerate\}|\\begin\{itemize\}|\\begin\{lstlisting\}|\\vspace\{)",
    )

    pos = 0
    while pos < len(body):
        m = pattern.search(body, pos)
        if not m:
            for chunk in re.split(r"\n\s*\n", body[pos:]):
                push_paragraph(chunk)
            break

        # Emit plain paragraphs preceding this command
        pre_txt = body[pos:m.start()]
        for chunk in re.split(r"\n\s*\n", pre_txt):
            push_paragraph(chunk)

        tok = m.group(1)
        if tok.startswith(r"\vspace"):
            _, pos = read_braced(body, m.end() - 1)
            continue

        if tok.startswith(r"\section"):
            starred = "*" in tok
            title_raw, pos = read_braced(body, m.end() - 1)
            runs = parse_inline(title_raw, short_map, labels)
            if not starred:
                sec_num += 1
                subsec_num = 0
                runs = [{"text": f"{sec_num}  ", "bold": True, "italic": False, "code": False, "sub": False, "sup": False}] + runs
            doc["blocks"].append({"type": "heading", "level": 1, "runs": runs})
            continue

        if tok.startswith(r"\subsection"):
            starred = "*" in tok
            title_raw, pos = read_braced(body, m.end() - 1)
            runs = parse_inline(title_raw, short_map, labels)
            if not starred:
                subsec_num += 1
                runs = [{"text": f"{sec_num}.{subsec_num}  ", "bold": True, "italic": False, "code": False, "sub": False, "sup": False}] + runs
            doc["blocks"].append({"type": "heading", "level": 2, "runs": runs})
            continue

        if tok == r"\begin{table}":
            end_i = body.find(r"\end{table}", m.end())
            blk = body[m.end():end_i]
            pos = end_i + len(r"\end{table}")
            tab_num += 1
            doc["blocks"].append(parse_table_block(blk, tab_num, short_map, labels))
            continue

        if tok == r"\begin{figure}":
            end_i = body.find(r"\end{figure}", m.end())
            blk = body[m.end():end_i]
            pos = end_i + len(r"\end{figure}")
            fig_num += 1
            doc["blocks"].append(parse_figure_block(blk, fig_num, short_map, labels))
            continue

        if tok == r"\begin{equation}":
            end_i = body.find(r"\end{equation}", m.end())
            blk = body[m.end():end_i]
            pos = end_i + len(r"\end{equation}")
            eq_num += 1
            blk_clean = re.sub(r"\\label\{[^}]+\}", "", blk).strip()
            runs = math_to_runs(blk_clean, {"bold": False, "italic": False, "code": False, "sub": False, "sup": False})
            doc["blocks"].append({"type": "equation", "num": str(eq_num), "runs": runs})
            continue

        if tok == r"\begin{align}":
            end_i = body.find(r"\end{align}", m.end())
            blk = body[m.end():end_i]
            pos = end_i + len(r"\end{align}")
            for line_eq in re.split(r"\\\\", blk):
                line_eq = line_eq.strip()
                if not line_eq:
                    continue
                eq_num += 1
                line_clean = re.sub(r"\\label\{[^}]+\}", "", line_eq).strip()
                runs = math_to_runs(line_clean, {"bold": False, "italic": False, "code": False, "sub": False, "sup": False})
                doc["blocks"].append({"type": "equation", "num": str(eq_num), "runs": runs})
            continue

        if tok == r"\[":
            end_i = body.find(r"\]", m.end())
            blk = body[m.end():end_i].strip()
            pos = end_i + 2
            runs = math_to_runs(blk, {"bold": False, "italic": False, "code": False, "sub": False, "sup": False})
            doc["blocks"].append({"type": "equation", "num": None, "runs": runs})
            continue

        if tok in (r"\begin{enumerate}", r"\begin{itemize}"):
            env = "enumerate" if "enumerate" in tok else "itemize"
            end_tag = f"\\end{{{env}}}"
            end_i = body.find(end_tag, m.end())
            blk = body[m.end():end_i]
            pos = end_i + len(end_tag)
            items_raw = re.split(r"\\item\b", blk)
            items = []
            for it in items_raw[1:]:
                it_clean = re.sub(r"\s+", " ", it).strip()
                if it_clean:
                    items.append(parse_inline(it_clean, short_map, labels))
            doc["blocks"].append({"type": "list", "ordered": env == "enumerate", "items": items})
            continue

        if tok == r"\begin{lstlisting}":
            opt_raw, cur = read_bracketed(body, m.end())
            end_i = body.find(r"\end{lstlisting}", cur)
            code_txt = body[cur:end_i].strip("\n")
            pos = end_i + len(r"\end{lstlisting}")
            lst_num += 1
            cap_runs: List[Dict[str, Any]] = [{"text": f"Listing {lst_num}. ", "bold": True, "italic": False, "code": False, "sub": False, "sup": False}]
            if opt_raw and "caption" in opt_raw:
                mc = re.search(r"caption\s*=\s*\{", opt_raw)
                if mc:
                    cr, _ = read_braced(opt_raw, mc.end() - 1)
                    cap_runs.extend(parse_inline(cr, short_map, labels))
            doc["blocks"].append({"type": "listing", "caption": cap_runs, "code": code_txt})
            continue

    return doc


def main() -> None:
    jobs = [
        (PAPER_DIR / "irt_genie_manuscript_full.tex", Path("/tmp/irt_genie_full_doc.json"), False),
        (PAPER_DIR / "irt_genie_manuscript.tex", Path("/tmp/irt_genie_blind_doc.json"), False),
        (PAPER_DIR / "cover_letter_brm.tex", Path("/tmp/irt_genie_cover_doc.json"), True),
    ]
    for src, dst, is_cov in jobs:
        parsed = parse_latex_document(src, is_cover=is_cov)
        dst.write_text(json.dumps(parsed, ensure_ascii=False, indent=2), encoding="utf-8")
        # Quick leak scan on serialized runs
        def walk_runs(obj):
            if isinstance(obj, dict):
                if "text" in obj and isinstance(obj["text"], str):
                    yield obj["text"]
                for k, v in obj.items():
                    if k != "code":
                        yield from walk_runs(v)
            elif isinstance(obj, list):
                for x in obj:
                    yield from walk_runs(x)
        bad = []
        for t in walk_runs(parsed):
            if re.search(r"\\[A-Za-z]+", t) or "$" in t or "{" in t or "}" in t:
                bad.append(t)
        ntab = sum(1 for b in parsed["blocks"] if b["type"] == "table")
        nfig = sum(1 for b in parsed["blocks"] if b["type"] == "figure")
        neq = sum(1 for b in parsed["blocks"] if b["type"] == "equation")
        print(f"Parsed {src.name} -> {dst.name}: blocks={len(parsed['blocks'])}, tables={ntab}, figs={nfig}, eqs={neq}, refs={len(parsed['references'])}, raw_leaks={len(bad)}")
        if bad:
            print("  SAMPLE LEAKS:", bad[:10])


if __name__ == "__main__":
    main()
