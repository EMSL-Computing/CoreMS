"""NumPy section headings in package docstrings."""

import ast
import re
from pathlib import Path

KNOWN_SECTIONS = {
    "Parameters",
    "Returns",
    "Yields",
    "Receives",
    "Other Parameters",
    "Raises",
    "Warns",
    "Warnings",
    "See Also",
    "Notes",
    "References",
    "Examples",
    "Attributes",
    "Methods",
    "Properties",
}

PACKAGE = Path(__file__).resolve().parents[1] / "corems"


def _leading_content(line):
    return line.strip()


def _is_dashes(text):
    return len(text) >= 2 and set(text) == {"-"}


def _next_nonempty(lines, start):
    for index in range(start, len(lines)):
        if lines[index].strip():
            return index
    return None


def _is_inline_example(text):
    return text.startswith(("{", "-", ">>>"))


def _custom_heading(text):
    words = text.split()
    if len(words) < 2:
        return False
    return all(re.fullmatch(r"[A-Z][A-Za-z]*", word) for word in words)


def _heading_name(text):
    """Return the section title when ``text`` is only a heading."""
    if text in KNOWN_SECTIONS:
        return text
    if text.endswith(":") and text[:-1] in KNOWN_SECTIONS:
        return text[:-1]
    if _custom_heading(text):
        return text
    return None


def _docstring_nodes(tree):
    for node in ast.walk(tree):
        if not isinstance(
            node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)
        ):
            continue
        body = getattr(node, "body", None)
        if not body or not isinstance(body[0], ast.Expr):
            continue
        value = body[0].value
        if isinstance(value, ast.Constant) and isinstance(value.value, str):
            yield node, value


def _heading_problems(path, lines):
    problems = []
    try:
        tree = ast.parse("".join(f"{line}\n" for line in lines))
    except SyntaxError as exc:
        return [f"{path}: {exc}"]
    for node, value in _docstring_nodes(tree):
        span = lines[value.lineno - 1 : value.end_lineno]
        for offset, line in enumerate(span):
            text = _leading_content(line)
            name = text[:-1] if text.endswith(":") else text
            if name in KNOWN_SECTIONS and text.endswith(":"):
                nxt_i = _next_nonempty(span, offset + 1)
                nxt = span[nxt_i].strip() if nxt_i is not None else ""
                if not _is_inline_example(nxt):
                    problems.append(
                        f"{path}:{value.lineno + offset}: colon heading {text!r}"
                    )
            if _custom_heading(text) or text in KNOWN_SECTIONS or (
                text.endswith(":") and text[:-1] in KNOWN_SECTIONS
            ):
                nxt_i = _next_nonempty(span, offset + 1)
                if nxt_i is None:
                    continue
                dashes = span[nxt_i].strip()
                heading = _heading_name(text)
                if heading and _is_dashes(dashes) and len(dashes) != len(heading):
                    problems.append(
                        f"{path}:{value.lineno + nxt_i}: "
                        f"underline for {heading!r} is {len(dashes)} "
                        f"not {len(heading)}"
                    )
    return problems


def _class_docstring(path, class_name):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == class_name:
            return ast.get_docstring(node) or ""
    raise AssertionError(f"{class_name} not found in {path}")


def test_class_methods_sections_stay():
    """Class Methods lists are rendered as their own section in the API docs."""
    expected = [
        (
            PACKAGE / "chroma_peak" / "factory" / "chroma_peak_classes.py",
            "GCPeak",
            "__len__",
        ),
        (
            PACKAGE / "mass_spectra" / "input" / "rawFileReader.py",
            "ThermoBaseClass",
            "set_msordertype",
        ),
        (
            PACKAGE / "mass_spectra" / "factory" / "lc_class.py",
            "MassSpectraBase",
            "add_mass_spectra",
        ),
        (
            PACKAGE / "mass_spectra" / "factory" / "lc_class.py",
            "LCMSCollection",
            "plot_tics",
        ),
    ]
    for path, class_name, entry in expected:
        doc = _class_docstring(path, class_name)
        assert "\nMethods\n-------\n" in doc
        assert entry in doc
    collection = _class_docstring(
        PACKAGE / "mass_spectra" / "factory" / "lc_class.py",
        "LCMSCollection",
    )
    assert "collection_location" in collection
    assert "TODO" not in collection


def test_numpy_section_headings():
    problems = []
    for path in sorted(PACKAGE.rglob("*.py")):
        lines = path.read_text(encoding="utf-8").splitlines()
        problems.extend(_heading_problems(path, lines))
    assert not problems, "\n".join(problems[:40])


def test_reader_docstring_prose():
    raw = (
        PACKAGE / "mass_spectra" / "input" / "rawFileReader.py"
    ).read_text(encoding="utf-8")
    mzml = (PACKAGE / "mass_spectra" / "input" / "mzml.py").read_text(encoding="utf-8")
    assert "instatiating" not in raw
    raw_tree = ast.parse(raw)
    thermo_init = None
    for node in raw_tree.body:
        if isinstance(node, ast.ClassDef) and node.name == "ThermoBaseClass":
            for item in node.body:
                if isinstance(item, ast.FunctionDef) and item.name == "__init__":
                    thermo_init = ast.get_docstring(item)
    assert thermo_init and "Parameters" in thermo_init
    mzml_tree = ast.parse(mzml)
    for node in mzml_tree.body:
        if isinstance(node, ast.ClassDef) and node.name == "MZMLSpectraParser":
            doc = ast.get_docstring(node) or ""
            assert "ThermoBaseClass" not in doc
            assert "SpectraParserInterface" in doc
            break
    else:
        raise AssertionError("MZMLSpectraParser not found")
