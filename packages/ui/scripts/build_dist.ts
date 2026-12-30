// Offline Node v22 TypeScript dist builder using `node:module` `stripTypeScriptTypes`.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import { execFileSync } from "node:child_process";
import {
  copyFileSync,
  existsSync,
  mkdirSync,
  readdirSync,
  readFileSync,
  rmSync,
  statSync,
  writeFileSync,
} from "node:fs";
import { stripTypeScriptTypes } from "node:module";
import { dirname, join, relative, resolve } from "node:path";
import { fileURLToPath } from "node:url";

export const ATTRIBUTION_BANNER =
  "Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)";

function collectTsFiles(dir: string, out: string[] = []): string[] {
  const entries = readdirSync(dir).sort();
  for (const name of entries) {
    const full = join(dir, name);
    const st = statSync(full);
    if (st.isDirectory()) {
      collectTsFiles(full, out);
    } else if (st.isFile() && name.endsWith(".ts") && !name.endsWith(".d.ts")) {
      out.push(full);
    }
  }
  return out;
}

/** Rewrite relative `.ts` / `.tsx` ESM module specifiers to `.js` after type stripping. */
export function rewriteRelativeTsSpecifiers(jsCode: string): string {
  // 1. Static import/export ... from "./foo.ts"
  let rewritten = jsCode.replace(
    /(\b(?:import|export)\s*(?:type\s*)?(?:\{[^}]*\}|\*\s+as\s+[A-Za-z_$][\w$]*|[A-Za-z_$][\w$]*(?:\s*,\s*(?:\{[^}]*\}|\*\s+as\s+[A-Za-z_$][\w$]*))?)\s+from\s*)(["'])(\.\.?\/[^"'\n]+?)\.tsx?\2/g,
    "$1$2$3.js$2",
  );
  // 2. Side-effect import "./foo.ts"
  rewritten = rewritten.replace(
    /(\bimport\s+)(["'])(\.\.?\/[^"'\n]+?)\.tsx?\2/g,
    "$1$2$3.js$2",
  );
  // 3. Dynamic import("./foo.ts")
  rewritten = rewritten.replace(
    /(\bimport\s*\(\s*)(["'])(\.\.?\/[^"'\n]+?)\.tsx?\2(\s*\))/g,
    "$1$2$3.js$2$4",
  );
  return rewritten;
}

export interface BuildDistSummary {
  distDir: string;
  jsFiles: string[];
  cssPath: string;
  indexPath: string;
}

export function buildUiDist(targetDistDir?: string): BuildDistSummary {
  const scriptDir = dirname(fileURLToPath(import.meta.url));
  const uiRoot = resolve(scriptDir, "..");
  const srcRoot = join(uiRoot, "src");
  const distDir = targetDistDir
    ? resolve(targetDistDir)
    : process.env.NUKLAIN_UI_DIST
      ? resolve(process.env.NUKLAIN_UI_DIST)
      : join(uiRoot, "dist");

  const assetsDir = join(distDir, "assets");
  const esmDir = join(assetsDir, "esm");

  rmSync(distDir, { recursive: true, force: true });
  mkdirSync(esmDir, { recursive: true });

  const tsFiles = collectTsFiles(srcRoot);
  const emittedJsFiles: string[] = [];

  for (const tsFile of tsFiles) {
    const relFromSrc = relative(srcRoot, tsFile).replace(/\\/g, "/");
    const relJs = relFromSrc.replace(/\.ts$/, ".js");
    const outJsPath = join(esmDir, relJs);
    mkdirSync(dirname(outJsPath), { recursive: true });

    const tsSource = readFileSync(tsFile, "utf-8");
    const stripped = stripTypeScriptTypes(tsSource, { mode: "strip" });
    const jsOutput = rewriteRelativeTsSpecifiers(stripped);
    writeFileSync(outJsPath, jsOutput, "utf-8");
    emittedJsFiles.push(outJsPath);
  }

  // Emit browser entrypoint at `dist/assets/app.js`
  const appJsPath = join(assetsDir, "app.js");
  const appJsContent = [
    `// ${ATTRIBUTION_BANNER}`,
    'import { mountWorkbench } from "./esm/main.js";',
    'export * from "./esm/main.js";',
    'if (typeof document !== "undefined") {',
    '  const boot = () => {',
    '    const root = document.getElementById("nuklain-app");',
    "    if (root && !root.dataset.mounted) {",
    "      mountWorkbench(root);",
    "    }",
    "  };",
    '  if (document.readyState === "loading") {',
    '    document.addEventListener("DOMContentLoaded", boot, { once: true });',
    "  } else {",
    "    boot();",
    "  }",
    "}",
    "",
  ].join("\n");
  writeFileSync(appJsPath, appJsContent, "utf-8");
  emittedJsFiles.push(appJsPath);

  // Copy stylesheet to `dist/assets/styles.css`
  const cssSrcPath = join(srcRoot, "styles", "workbench.css");
  const cssDistPath = join(assetsDir, "styles.css");
  if (existsSync(cssSrcPath)) {
    copyFileSync(cssSrcPath, cssDistPath);
  } else {
    writeFileSync(
      cssDistPath,
      `/* ${ATTRIBUTION_BANNER} */\nbody { margin: 0; font-family: system-ui, sans-serif; }\n`,
      "utf-8",
    );
  }

  // Transform `index.html` into `dist/index.html`
  const indexSrcPath = join(uiRoot, "index.html");
  const indexDistPath = join(distDir, "index.html");
  let html = readFileSync(indexSrcPath, "utf-8");
  html = html
    .replace("./src/styles/workbench.css", "./assets/styles.css")
    .replace("./src/main.ts", "./assets/app.js");
  if (!html.includes(ATTRIBUTION_BANNER)) {
    throw new Error("Built index.html is missing required ATTRIBUTION banner.");
  }
  writeFileSync(indexDistPath, html, "utf-8");

  // Verify every emitted `.js` file parses cleanly with `node --check`
  for (const jsPath of emittedJsFiles) {
    execFileSync(process.execPath, ["--check", jsPath], { stdio: "pipe" });
  }

  return {
    distDir,
    jsFiles: emittedJsFiles,
    cssPath: cssDistPath,
    indexPath: indexDistPath,
  };
}

const isMain =
  typeof process !== "undefined" &&
  Array.isArray(process.argv) &&
  process.argv[1] !== undefined &&
  resolve(process.argv[1]) === resolve(fileURLToPath(import.meta.url));

if (isMain) {
  const summary = buildUiDist();
  console.log(
    `Built NuklAIn UI dist at ${summary.distDir} (${summary.jsFiles.length} JS modules checked).`,
  );
}
