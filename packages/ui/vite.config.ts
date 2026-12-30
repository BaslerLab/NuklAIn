// Vite development and bundling configuration for NuklAIn UI.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

export interface ViteProxyRule {
  target: string;
  ws?: boolean;
  changeOrigin?: boolean;
}

export interface ViteWorkbenchConfig {
  base: string;
  server: {
    host: string;
    port: number;
    proxy: Record<string, ViteProxyRule>;
  };
  build: {
    outDir: string;
    assetsDir: string;
    emptyOutDir: boolean;
    sourcemap: boolean;
  };
}

const config: ViteWorkbenchConfig = {
  base: "./",
  server: {
    host: "127.0.0.1",
    port: 5173,
    proxy: {
      "/api": {
        target: "http://127.0.0.1:8765",
        changeOrigin: true,
      },
      "/ws": {
        target: "ws://127.0.0.1:8765",
        ws: true,
      },
    },
  },
  build: {
    outDir: "dist",
    assetsDir: "assets",
    emptyOutDir: true,
    sourcemap: false,
  },
};

export default config;
