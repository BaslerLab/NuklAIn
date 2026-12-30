// Offline TypeScript syntax, stripTypeScriptTypes, relative import, and ESM `--check` verifier.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import { execFileSync } from "node:child_process";
import {
  existsSync,
  mkdirSync,
  mkdtempSync,
  readdirSync,
  readFileSync,
  rmSync,
  statSync,
  writeFileSync,
} from "node:fs";
import { stripTypeScriptTypes } from "node:module";
import os from "node:os";
import { dirname, join, relative, resolve } from "node:path";
import { fileURLToPath } from "node:url";

import { ATTRIBUTION_BANNER, rewriteRelativeTsSpecifiers } from "./build_dist.ts";

function collectTsFilesRecursive(dir: string, out: string[] = []): string[] {
  if (!existsSync(dir)) {
    return out;
  }
  const entries = readdirSync(dir).sort();
  for (const name of entries) {
    const full = join(dir, name);
    const st = statSync(full);
    if (st.isDirectory()) {
      collectTsFilesRecursive(full, out);
    } else if (st.isFile() && name.endsWith(".ts") && !name.endsWith(".d.ts")) {
      out.push(full);
    }
  }
  return out;
}

function validateRelativeImports(tsFile: string, source: string, uiRoot: string): string[] {
  const errors: string[] = [];
  const fileDir = dirname(tsFile);
  const relFile = relative(uiRoot, tsFile).replace(/\\/g, "/");
  const strippedComments = source
    .replace(/\/\*[\s\S]*?\*\//g, "")
    .replace(/^\s*\/\/.*$/gm, "");
  const importRegex = /^[ \t]*(?:import|export)\s+[^\n;]*(["'])(\.\.?\/[^"'\n]+?)\1/gm;

  for (const match of strippedComments.matchAll(importRegex)) {
    const spec = match[2];
    if (!spec) {
      continue;
    }
    if (!spec.endsWith(".ts")) {
      errors.push(`${relFile}: relative import '${spec}' must end with '.ts' for Node strip-types.`);
      continue;
    }
    const targetPath = resolve(fileDir, spec);
    if (!existsSync(targetPath)) {
      errors.push(`${relFile}: missing imported module '${spec}' (resolved ${targetPath}).`);
    }
  }
  return errors;
}

export function runOfflineTypecheck(uiRootOverride?: string): { checkedFiles: number } {
  const scriptDir = dirname(fileURLToPath(import.meta.url));
  const uiRoot = uiRootOverride ? resolve(uiRootOverride) : resolve(scriptDir, "..");

  const tsFiles = [
    ...collectTsFilesRecursive(join(uiRoot, "src")),
    ...collectTsFilesRecursive(join(uiRoot, "scripts")),
    ...collectTsFilesRecursive(join(uiRoot, "tests")),
  ];

  const tempDir = mkdtempSync(join(os.tmpdir(), "nkl-typecheck-"));
  const allErrors: string[] = [];

  try {
    for (const tsFile of tsFiles) {
      const rel = relative(uiRoot, tsFile).replace(/\\/g, "/");
      const source = readFileSync(tsFile, "utf-8");

      if (!source.includes(ATTRIBUTION_BANNER)) {
        allErrors.push(`${rel}: missing required attribution header.`);
      }

      allErrors.push(...validateRelativeImports(tsFile, source, uiRoot));

      let jsCode: string;
      try {
        const stripped = stripTypeScriptTypes(source, { mode: "strip" });
        jsCode = rewriteRelativeTsSpecifiers(stripped);
      } catch (err) {
        const msg = err instanceof Error ? err.message : String(err);
        allErrors.push(`${rel}: stripTypeScriptTypes failed: ${msg}`);
        continue;
      }

      const outPath = join(tempDir, rel.replace(/\.ts$/, ".mjs"));
      mkdirSync(dirname(outPath), { recursive: true });
      writeFileSync(outPath, jsCode, "utf-8");

      try {
        execFileSync(process.execPath, ["--check", outPath], { stdio: "pipe" });
      } catch (err) {
        const msg = err instanceof Error ? err.message : String(err);
        allErrors.push(`${rel}: node --check failed: ${msg}`);
      }
    }
  } finally {
    rmSync(tempDir, { recursive: true, force: true });
  }

  if (allErrors.length > 0) {
    throw new Error(`Offline UI typecheck failed:\n- ${allErrors.join("\n- ")}`);
  }
  return { checkedFiles: tsFiles.length };
}

const isMain =
  typeof process !== "undefined" &&
  Array.isArray(process.argv) &&
  process.argv[1] !== undefined &&
  resolve(process.argv[1]) === resolve(fileURLToPath(import.meta.url));

if (isMain) {
  const res = runOfflineTypecheck();
  console.log(`NuklAIn UI offline typecheck passed (${res.checkedFiles} TS file(s)).`);
}
