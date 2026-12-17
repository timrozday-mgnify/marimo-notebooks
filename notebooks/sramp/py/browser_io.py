"""The notebook's browser side: I/O that needs the browser, for the modules beside it.

* :data:`BASE`, :func:`url`: the notebook's own address, which its ``public/`` files are under;
* :func:`fetch`: a URL's bytes, or a byte range of them, from Cache Storage when the SILVA pack
  is stored there, else from the network;
* :func:`mapseq`, :func:`cmsearch`: MAPseq and Infernal's cmsearch, built for WebAssembly
  (``tools/``), on files in Pyodide's filesystem;
* :func:`mount_workspace`/:func:`save_workspace`: ``/workspace`` (the genomes and their kernel
  parts) kept in this browser's IndexedDB;
* :func:`stored_pack`/:func:`store_pack`/:func:`remove_pack`: the SILVA pack in Cache Storage;
* :class:`Sheet`: a spreadsheet-like editor for the genomes' names and taxa.
"""

from __future__ import annotations

import asyncio
import json
import re
from pathlib import Path
from typing import Any

import anywidget
import js  # type: ignore[import-not-found]
import pyodide_js  # type: ignore[import-not-found]
import traitlets
from pyodide.code import run_js  # type: ignore[import-not-found]
from pyodide.ffi import create_once_callable, to_js  # type: ignore[import-not-found]
from pyodide.http import pyfetch  # type: ignore[import-not-found]

SILVA_CACHE = "silva-pack"
WORKSPACE = "/workspace"

# The notebook's folder on the site: marimo's worker runs from <notebook>/assets/.
BASE = str(js.location.origin) + str(js.location.pathname).rsplit("/assets/", 1)[0] + "/"


def url(path: str) -> str:
    """A path in the notebook's folder ("public/...") as an absolute URL; a URL as it is."""
    return path if "://" in path else BASE + path.lstrip("/")


def js_bytes(buffer: Any) -> bytes:
    """A JS ``ArrayBuffer``'s bytes, through Pyodide's filesystem rather than ``to_bytes()``:
    once a long session's heap passes 2 GB, Pyodide's own JS-to-Python copies all throw
    "RangeError: offset is out of bounds"; the filesystem's reads do not."""
    import os

    from js import Uint8Array

    path = "/tmp/.js_bytes"  # no await between write and read: one path does
    pyodide_js.FS.writeFile(path, Uint8Array.new(buffer))
    try:
        with open(path, "rb") as f:
            return f.read()
    finally:
        os.remove(path)


def unsigned(text: str) -> str:
    """``text`` with every URL's query dropped, so no signed download link is shown."""
    return re.sub(r"(https?://[^\s?'\"]+)\?[^\s'\"]*", r"\1", text)


def message(exc: BaseException) -> str:
    """What the notebook shows of a failed step."""
    return unsigned(str(exc)) or type(exc).__name__


async def fetch(
    source: str,
    start: int | None = None,
    end: int | None = None,
    *,
    method: str = "GET",
    headers: dict[str, str] | None = None,
    body: str | None = None,
) -> bytes:
    """``source``'s bytes, or bytes ``[start, end)``: the stored copy when Cache Storage has one.
    A refused cross-origin request (CORS) fails here as a network error."""
    source = url(source)
    extra = {"method": method, **({"body": body} if body is not None else {})}
    stored = method == "GET" and not headers and await js.caches.match(source)
    if stored:
        blob = await stored.blob()
        if start is not None:
            blob = blob.slice(start, end)
        return js_bytes(await blob.arrayBuffer())
    ranged = start is not None and end is not None
    headers = {**(headers or {}), **({"Range": f"bytes={start}-{end - 1}"} if ranged else {})}
    try:
        res = await pyfetch(source, headers=headers, cache="no-store", **extra)
    except Exception as e:
        raise OSError(f"{unsigned(source)}: {e} (offline, or the server refuses this site: CORS)") from None
    if not res.ok:
        raise OSError(f"{unsigned(source)}: HTTP {res.status}")
    if ranged and res.status != 206:
        raise OSError(f"{unsigned(source)}: the server ignored a Range request")
    return js_bytes(await res.js_response.arrayBuffer())


# A WebAssembly tool run in marimo's worker: files are copied between the two filesystems in JS.
_RUN_TOOL = run_js(
    """(async (module, label, args, inputs, outputs, out, FS) => {
  const { default: Tool } = await import(module);
  const lines = [], errors = [];
  const m = await Tool({ print: (s) => lines.push(s), printErr: (s) => errors.push(s), quit: (status) => { throw { status }; } });
  const dir = (p) => p.slice(0, p.lastIndexOf("/")) || "/";
  for (const path of inputs) { m.FS.mkdirTree(dir(path)); m.FS.writeFile(path, FS.readFile(path)); }
  let status = 0;
  try { status = m.callMain(args); } catch (e) { if (e?.status === undefined) throw e; status = e.status; }
  if (status) throw new Error(`${label} exited with ${status}: ${errors.slice(-3).join(" ")}`);
  if (out) FS.writeFile(out, lines.length ? lines.join("\\n") + "\\n" : "");
  for (const path of outputs) { FS.mkdirTree(dir(path)); FS.writeFile(path, m.FS.readFile(path)); }
  return m.HEAPU8.length;
})"""
)


async def _tool(module: str, label: str, step: dict[str, Any]) -> int:
    return await _RUN_TOOL(
        url(module),
        label,
        to_js(step["args"]),
        to_js(step["inputs"]),
        to_js(step.get("outputs", [])),
        step.get("out"),
        pyodide_js.FS,
    )


async def mapseq(step: dict[str, Any]) -> int:
    """One MAPseq run: ``step`` as genome_service.mini_db gives it. Answers its heap size in bytes."""
    return await _tool("public/vendor/mapseq/mapseq.mjs", "MAPseq", step)


SSU_CM = "/infernal/ssu.cm"  # Rfam's bacterial and archaeal SSU rRNA families


async def cmsearch(fasta: str, out: str) -> str:
    """cmsearch with Rfam's SSU models on ``fasta`` (workspace_service.ssu_step), its table at
    ``out``; the models fetched the first time. Answers the models' path."""
    import workspace_service

    if not Path(SSU_CM).exists():
        Path(SSU_CM).parent.mkdir(parents=True, exist_ok=True)
        Path(SSU_CM).write_bytes(await fetch("public/vendor/infernal/ssu.cm"))
    await _tool("public/vendor/infernal/cmsearch.mjs", "cmsearch", workspace_service.ssu_step(fasta, SSU_CM, out))
    return SSU_CM


async def _syncfs(populate: bool) -> None:
    done = asyncio.get_event_loop().create_future()
    pyodide_js.FS.syncfs(
        populate,
        create_once_callable(lambda e=None: done.set_exception(OSError(str(e))) if e else done.set_result(None)),
    )
    await done


async def mount_workspace() -> None:
    """``/workspace`` from this browser's IndexedDB, as last saved."""
    pyodide_js.FS.mkdirTree(WORKSPACE)
    pyodide_js.FS.mount(pyodide_js.FS.filesystems.IDBFS, to_js({}), WORKSPACE)
    await _syncfs(True)


async def save_workspace() -> None:
    """Write ``/workspace`` back to IndexedDB. It replaces what is there: with the notebook open in
    two tabs, the later writer's genomes win."""
    try:
        await _syncfs(False)
    except OSError as e:  # storage full, private window: the workspace then lasts this tab only
        js.console.warn(f"The genome workspace could not be saved in this browser: {e}")


# ---------------------------------------------------------------------- SILVA pack


async def stored_pack(silva_url: str) -> dict[str, Any] | None:
    """The stored SILVA pack's manifest, or None unless every file of it is stored (the
    manifest goes in last, so a download cut short is not a pack)."""
    cache = await js.caches.open(SILVA_CACHE)
    res = await cache.match(url(silva_url + "manifest.json"))
    if not res:
        return None
    manifest = json.loads(await res.text())
    for rel in manifest["files"]:
        if not await cache.match(url(silva_url + rel)):
            return None
    return manifest


async def store_pack(silva_url: str, manifest: dict[str, Any], say) -> None:  # type: ignore[no-untyped-def]
    """Download the SILVA pack into Cache Storage (its digests are checked where it is read)."""
    cache = await js.caches.open(SILVA_CACHE)
    files = list(manifest["files"].items())
    for i, (rel, entry) in enumerate(files):
        say(f"{rel} ({i + 1} of {len(files)}, {entry['size'] / 1e6:.1f} MB)")
        res = await js.fetch(url(silva_url + rel))
        if not res.ok:
            raise OSError(f"{silva_url}{rel}: HTTP {res.status}")
        blob = await res.blob()
        if blob.size != entry["size"]:
            raise OSError(f"{rel}: {blob.size} bytes, not the manifest's {entry['size']}.")
        await cache.put(url(silva_url + rel), js.Response.new(blob))
    await cache.put(url(silva_url + "manifest.json"), js.Response.new(json.dumps(manifest)))


async def remove_pack() -> None:
    await js.caches.delete(SILVA_CACHE)


class Sheet(anywidget.AnyWidget):
    """An editable table like a spreadsheet's, where marimo's data_editor has no per-cell choices.
    A row's ``_options`` (column -> values) are its cell's choices: a ▾ in the cell (or the down
    arrow) opens them in a list under it, and any other value may still be typed. A tab-separated
    paste (from a spreadsheet) fills the cells from the one pasted into, rightwards and down; a
    drag (or shift-click) picks a block of cells, which copies as tab-separated text. ``rows`` is
    the table as edited, ``_options`` kept."""

    _esm = """
    function render({ model, el }) {
      const cols = model.get("columns"), rows = model.get("rows").map((r) => ({ ...r }));
      const cells = [];
      let anchor = null, sel = null, open = null;  // [row, col]; [r0, c0, r1, c1]; the list shown
      const commit = () => { model.set("rows", rows.map((r) => ({ ...r }))); model.save_changes(); };
      const style = document.createElement("style");
      style.textContent = `
        .sheet { border-collapse: collapse; width: 100%; table-layout: fixed; font-size: 0.85rem; }
        .sheet th { text-align: left; font-weight: 600; padding: 2px 4px; }
        .sheet th:last-child { width: 45%; }  /* ponytail: the last column is the long one (lineages) */
        .sheet td { padding: 0; border: 1px solid var(--slate-6, #ddd); position: relative; }
        .sheet input { width: 100%; min-width: 0; box-sizing: border-box; border: 0; padding: 3px 4px; font: inherit;
          background: transparent; color: inherit; }
        .sheet td.choices input { padding-right: 20px; }
        .sheet input.choose { background: var(--amber-3, #fff4d6); }
        .sheet td.picked { outline: 2px solid var(--blue-8, #4a90d9); outline-offset: -2px; }
        .sheet .pick { position: absolute; top: 0; right: 0; bottom: 0; width: 18px; border: 0; padding: 0; cursor: pointer;
          background: transparent; color: var(--slate-11, #555); font-size: 0.7rem; }
        .sheet .pick:hover { background: var(--slate-4, #eee); }
        .sheet-menu { position: fixed; inset: auto; margin: 0; padding: 2px 0; box-sizing: border-box; overflow-y: auto;
          max-height: 16rem; border: 1px solid var(--slate-7, #ccc); border-radius: 4px; font-size: 0.8rem;
          background: var(--slate-1, #fff); color: var(--slate-12, #111); box-shadow: 0 4px 14px rgb(0 0 0 / 0.18); }
        .sheet-menu [role=option] { padding: 4px 8px; cursor: pointer; overflow-wrap: anywhere; }
        .sheet-menu [role=option].on { background: var(--blue-4, #e1ecfa); }`;
      const table = Object.assign(document.createElement("table"), { className: "sheet" });
      table.createTHead().insertRow().append(...cols.map((c) => Object.assign(document.createElement("th"), { textContent: c })));
      const pick = (to) => {
        sel = anchor && [Math.min(anchor[0], to[0]), Math.min(anchor[1], to[1]), Math.max(anchor[0], to[0]), Math.max(anchor[1], to[1])];
        cells.forEach((row, r) => row.forEach((input, c) => input.parentElement.classList.toggle("picked",
          !!sel && (sel[0] !== sel[2] || sel[1] !== sel[3]) && r >= sel[0] && r <= sel[2] && c >= sel[1] && c <= sel[3])));
      };
      const close = () => { if (open) { open.menu.remove(); open = null; } };
      const move = (step) => {
        open.at = Math.max(0, Math.min(open.items.length - 1, open.at + step));
        open.items.forEach((item, i) => item.classList.toggle("on", i === open.at));
        open.items[open.at].scrollIntoView({ block: "nearest" });
      };
      // The list is a popover, drawn above the page: no scrolling panel clips it, and it sits
      // under its cell (flipped above it when there is no room below).
      const show = (td, input, options, choose) => {
        close();
        const menu = Object.assign(document.createElement("div"), { className: "sheet-menu" });
        menu.setAttribute("popover", "manual");
        menu.setAttribute("role", "listbox");
        const items = options.map((o) => {
          const item = Object.assign(document.createElement("div"), { textContent: o, title: o });
          item.setAttribute("role", "option");
          item.addEventListener("mousedown", (e) => { e.preventDefault(); choose(o); });
          return item;
        });
        menu.append(...items);
        el.append(menu);
        const box = td.getBoundingClientRect();
        Object.assign(menu.style, { left: `${box.left}px`, top: `${box.bottom}px`, minWidth: `${box.width}px`,
          maxWidth: `${Math.max(box.width, Math.min(560, innerWidth - box.left - 8))}px` });
        menu.showPopover?.();
        if (box.bottom + menu.offsetHeight > innerHeight && box.top > menu.offsetHeight) menu.style.top = `${box.top - menu.offsetHeight}px`;
        open = { menu, items, at: Math.max(0, options.indexOf(input.value)), input };
        move(0);
      };
      const scrolled = (e) => { if (open && !open.menu.contains(e.target)) close(); };
      addEventListener("scroll", scrolled, true);
      addEventListener("resize", close);
      const body = table.createTBody();
      rows.forEach((row, r) => {
        const tr = body.insertRow();
        cells.push(cols.map((col, c) => {
          const input = Object.assign(document.createElement("input"), { value: row[col] ?? "" });
          input.setAttribute("aria-label", `${col} of ${row[cols[0]]}`);
          const options = row._options?.[col] ?? [];
          const td = tr.insertCell();
          td.append(input);
          const set = (value) => { input.value = value; row[col] = value; input.dispatchEvent(new Event("input")); commit(); };
          if (options.length) {
            td.classList.add("choices");
            const mark = () => {
              input.classList.toggle("choose", !input.value);
              input.title = input.value ? "" : `${options.length} SILVA suggestions: pick one (▾) or type`;
            };
            mark();
            input.addEventListener("input", mark);
            const choose = (o) => { set(o); close(); input.focus(); };
            const button = Object.assign(document.createElement("button"), { className: "pick", type: "button", textContent: "▾" });
            button.setAttribute("aria-label", `${col} choices of ${row[cols[0]]}`);
            button.addEventListener("mousedown", (e) => e.preventDefault());  // keep the input's focus
            button.addEventListener("click", () => (open?.input === input ? close() : (input.focus(), show(td, input, options, choose))));
            td.append(button);
            input.addEventListener("keydown", (e) => {
              if (e.key === "ArrowDown" || e.key === "ArrowUp") {
                e.preventDefault();
                if (open?.input !== input) show(td, input, options, choose);
                else move(e.key === "ArrowDown" ? 1 : -1);
              } else if (e.key === "Enter" && open?.input === input) {
                e.preventDefault();
                choose(options[open.at]);
              } else if (e.key === "Escape") close();
            });
            input.addEventListener("blur", () => { if (open?.input === input) close(); });
          }
          input.addEventListener("change", () => { row[col] = input.value; commit(); });
          input.addEventListener("mousedown", (e) => {
            if (e.shiftKey && anchor) { e.preventDefault(); pick([r, c]); } else { anchor = [r, c]; pick([r, c]); }
          });
          input.addEventListener("mouseenter", (e) => { if (e.buttons === 1 && anchor) pick([r, c]); });
          input.addEventListener("paste", (e) => {
            const text = e.clipboardData.getData("text/plain").replace(/\\r/g, "").replace(/\\n$/, "");
            if (!/[\\t\\n]/.test(text)) return;  // one value: the input's own paste
            e.preventDefault();
            const [r0, c0] = sel ? [sel[0], sel[1]] : [r, c];
            text.split("\\n").forEach((line, i) => line.split("\\t").forEach((v, j) => {
              const cell = cells[r0 + i]?.[c0 + j];
              if (cell) { cell.value = v; rows[r0 + i][cols[c0 + j]] = v; cell.dispatchEvent(new Event("input")); }
            }));
            commit();
          });
          return input;
        }));
      });
      table.addEventListener("copy", (e) => {
        if (!sel || (sel[0] === sel[2] && sel[1] === sel[3])) return;  // one cell: the input's own copy
        e.preventDefault();
        const lines = [];
        for (let r = sel[0]; r <= sel[2]; r++) lines.push(cells[r].slice(sel[1], sel[3] + 1).map((i) => i.value).join("\\t"));
        e.clipboardData.setData("text/plain", lines.join("\\n"));
      });
      el.append(style, table);
      return () => { close(); removeEventListener("scroll", scrolled, true); removeEventListener("resize", close); };
    }
    export default { render };
    """
    columns = traitlets.List(traitlets.Unicode()).tag(sync=True)
    rows = traitlets.List(traitlets.Dict()).tag(sync=True)
