// NuklAIn Tauri v2 desktop wrapper runtime: loopback sidecar lifecycle, CSPRNG bearer auth, and WebView bootstrap.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};
use std::sync::Mutex;
use std::thread;
use std::time::{Duration, Instant};

use tauri::{AppHandle, Manager, RunEvent, Url, WindowEvent};
use tauri_plugin_shell::process::CommandChild;
use tauri_plugin_shell::ShellExt;

const SIDECAR_BIN_NAME: &str = "nuklain-daemon";
const LOOPBACK_HOST: &str = "127.0.0.1";
const HEALTH_PATH: &str = "/api/health";
const HEALTH_TIMEOUT: Duration = Duration::from_secs(20);
const HEALTH_POLL_INTERVAL: Duration = Duration::from_millis(60);

const BASE64URL_ALPHABET: &[u8; 64] =
    b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";

struct SidecarState {
    child: Mutex<Option<CommandChild>>,
}

fn bind_free_loopback_port() -> Result<u16, String> {
    let listener = TcpListener::bind((LOOPBACK_HOST, 0))
        .map_err(|err| format!("Failed to bind free loopback port: {err}"))?;
    let addr = listener
        .local_addr()
        .map_err(|err| format!("Failed to inspect bound loopback socket: {err}"))?;
    Ok(addr.port())
}

fn encode_base64url_no_pad(bytes: &[u8]) -> String {
    let mut out = String::with_capacity((bytes.len() * 4 + 2) / 3);
    for chunk in bytes.chunks(3) {
        let b0 = u32::from(chunk[0]);
        let b1 = if chunk.len() > 1 { u32::from(chunk[1]) } else { 0 };
        let b2 = if chunk.len() > 2 { u32::from(chunk[2]) } else { 0 };
        let triple = (b0 << 16) | (b1 << 8) | b2;

        out.push(BASE64URL_ALPHABET[((triple >> 18) & 0x3F) as usize] as char);
        out.push(BASE64URL_ALPHABET[((triple >> 12) & 0x3F) as usize] as char);
        if chunk.len() > 1 {
            out.push(BASE64URL_ALPHABET[((triple >> 6) & 0x3F) as usize] as char);
        }
        if chunk.len() > 2 {
            out.push(BASE64URL_ALPHABET[(triple & 0x3F) as usize] as char);
        }
    }
    out
}

fn generate_bearer_token() -> Result<String, String> {
    let mut entropy = [0u8; 32];
    getrandom::getrandom(&mut entropy)
        .map_err(|err| format!("Failed to read OS CSPRNG entropy for session token: {err}"))?;
    Ok(encode_base64url_no_pad(&entropy))
}

fn wait_for_health(port: u16, timeout: Duration) -> Result<(), String> {
    let addr = format!("{LOOPBACK_HOST}:{port}");
    let request = format!(
        "GET {HEALTH_PATH} HTTP/1.1\r\nHost: {addr}\r\nConnection: close\r\n\r\n"
    );
    let deadline = Instant::now() + timeout;

    while Instant::now() < deadline {
        if let Ok(mut stream) = TcpStream::connect(&addr) {
            let _ = stream.set_read_timeout(Some(Duration::from_millis(500)));
            let _ = stream.set_write_timeout(Some(Duration::from_millis(500)));
            if stream.write_all(request.as_bytes()).is_ok() {
                let mut response = String::new();
                if stream.read_to_string(&mut response).is_ok() {
                    let status_ok = response.starts_with("HTTP/1.1 200")
                        || response.starts_with("HTTP/1.0 200");
                    if status_ok && response.contains("\"status\"") && response.contains("\"ok\"") {
                        return Ok(());
                    }
                }
            }
        }
        thread::sleep(HEALTH_POLL_INTERVAL);
    }

    Err(format!(
        "Timed out after {}s waiting for {SIDECAR_BIN_NAME} health endpoint on http://{addr}{HEALTH_PATH}",
        timeout.as_secs()
    ))
}

fn shutdown_sidecar(app: &AppHandle) {
    if let Some(state) = app.try_state::<SidecarState>() {
        if let Ok(mut guard) = state.child.lock() {
            if let Some(child) = guard.take() {
                let _ = child.kill();
            }
        }
    }
}

/// Launch the NuklAIn desktop application and supervised localhost sidecar.
#[cfg_attr(mobile, tauri::mobile_entry_point)]
pub fn run() {
    let app = tauri::Builder::default()
        .plugin(tauri_plugin_shell::init())
        .setup(|app| {
            let port = bind_free_loopback_port()?;
            let token = generate_bearer_token()?;
            let port_str = port.to_string();

            let sidecar_cmd = app
                .shell()
                .sidecar(SIDECAR_BIN_NAME)
                .map_err(|err| format!("Failed to locate `{SIDECAR_BIN_NAME}` sidecar: {err}"))?;

            let (mut rx, child) = sidecar_cmd
                .args([
                    "--host",
                    LOOPBACK_HOST,
                    "--port",
                    &port_str,
                    "--token",
                    &token,
                ])
                .spawn()
                .map_err(|err| format!("Failed to spawn `{SIDECAR_BIN_NAME}` sidecar: {err}"))?;

            app.manage(SidecarState {
                child: Mutex::new(Some(child)),
            });

            // Drain sidecar stdout/stderr events continuously so pipe buffers never stall.
            tauri::async_runtime::spawn(async move {
                while let Some(_event) = rx.recv().await {}
            });

            let target_url_str = format!("http://{LOOPBACK_HOST}:{port}/?token={token}");
            let target_url = Url::parse(&target_url_str)
                .map_err(|err| format!("Invalid sidecar bootstrap URL `{target_url_str}`: {err}"))?;

            let handle = app.handle().clone();
            thread::spawn(move || {
                if let Err(err) = wait_for_health(port, HEALTH_TIMEOUT) {
                    eprintln!("nuklain-desktop sidecar startup error: {err}");
                    return;
                }
                if let Some(window) = handle.get_webview_window("main") {
                    if let Err(err) = window.navigate(target_url) {
                        eprintln!("nuklain-desktop window navigation error: {err}");
                    }
                }
            });

            Ok(())
        })
        .on_window_event(|window, event| {
            if matches!(
                event,
                WindowEvent::CloseRequested { .. } | WindowEvent::Destroyed
            ) {
                shutdown_sidecar(window.app_handle());
            }
        })
        .build(tauri::generate_context!())
        .expect("error while building NuklAIn Tauri v2 desktop application");

    app.run(|app_handle, event| {
        if matches!(event, RunEvent::Exit | RunEvent::ExitRequested { .. }) {
            shutdown_sidecar(app_handle);
        }
    });
}

#[cfg(test)]
mod tests {
    use super::{bind_free_loopback_port, encode_base64url_no_pad, generate_bearer_token};

    #[test]
    fn bearer_token_is_urlsafe_and_256bit() {
        let token = generate_bearer_token().expect("OS entropy should produce token");
        assert_eq!(token.len(), 43);
        assert!(token
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_'));
    }

    #[test]
    fn base64url_matches_known_vector() {
        assert_eq!(encode_base64url_no_pad(b"nuklain"), "bnVrbGFpbg");
    }

    #[test]
    fn binds_non_zero_loopback_port() {
        let port = bind_free_loopback_port().expect("loopback bind should succeed");
        assert!(port > 0);
    }
}
