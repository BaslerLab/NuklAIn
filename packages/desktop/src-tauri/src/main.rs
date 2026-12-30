// Desktop executable entrypoint for NuklAIn (Tauri v2).
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

fn main() {
    nuklain_desktop_lib::run();
}
