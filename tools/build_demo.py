#!/usr/bin/env python3
"""Sync shaders/spectremap.glsl and compiled Wasm into demo/ for GitHub Pages."""
import pathlib
import shutil

repo = pathlib.Path(__file__).resolve().parent.parent
shutil.copy2(repo / "shaders" / "spectremap.glsl", repo / "demo" / "spectremap.glsl")
wasm_src = (
    repo / "wasm" / "target" / "wasm32-unknown-unknown" / "release"
    / "spectremap_wasm.wasm"
)
if wasm_src.exists():
    shutil.copy2(wasm_src, repo / "demo" / "spectremap.wasm")
print("Synced demo/spectremap.glsl and demo/spectremap.wasm.")
