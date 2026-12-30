// Playwright end-to-end UI spec for NuklAIn Workbench and Fred Copilot.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import { expect, test, type Page } from "@playwright/test";

const ATTRIBUTION =
  "Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)";

const DEFAULT_TOKEN = process.env.NUKLAIN_DAEMON_TOKEN ?? "";
const DEFAULT_UI_URL = DEFAULT_TOKEN
  ? `http://127.0.0.1:8765/?token=${encodeURIComponent(DEFAULT_TOKEN)}`
  : "http://127.0.0.1:8765/?token=";
const TARGET_UI_URL = process.env.NUKLAIN_UI_URL || DEFAULT_UI_URL;

async function waitForDaemonReady(page: Page): Promise<void> {
  await page.waitForSelector('#nuklain-app[data-mounted="1"]', { timeout: 10_000 });
  await expect(page.locator(".nkl-footer-bar")).toContainText(ATTRIBUTION);
  await expect(page.locator(".nkl-daemon-pill")).toContainText("(ok)", { timeout: 10_000 });
  await expect(page.locator(".nkl-ws-badge")).toHaveText("open", { timeout: 10_000 });
}

test.describe("NuklAIn Workbench E2E", () => {
  test("loads demo construct, switches all panes, syncs 1D<->3D, streams/stops/reverts Fred, and hits <8ms pan/zoom", async ({
    page,
  }) => {
    await page.goto(TARGET_UI_URL, { waitUntil: "domcontentloaded" });
    await waitForDaemonReady(page);

    // 1. Load Demo Construct (nkl_syn_workbench, 5,400 bp)
    await page.getByRole("button", { name: "Load Demo Construct" }).click();
    await expect(page.locator(".nkl-construct-tab.is-active")).toContainText("nkl_syn_workbench");
    await expect(page.locator(".nkl-construct-tab.is-active")).toContainText("5,400 bp");
    await expect(page.locator(".nkl-status-strip")).toContainText("nkl_syn_workbench");

    // 2. Circular Map pane + Gate 7 <8 ms/frame pan/zoom interactive check
    const circularCanvas = page.locator(".nkl-circular-viewer canvas.nkl-canvas");
    await expect(circularCanvas).toBeVisible();
    const circBox = await circularCanvas.boundingBox();
    expect(circBox).not.toBeNull();

    const benchResult = await page.evaluate(async () => {
      const canvas = document.querySelector(".nkl-circular-viewer canvas.nkl-canvas");
      if (!canvas) {
        throw new Error("Circular canvas not found");
      }
      const rect = canvas.getBoundingClientRect();
      const cx = rect.left + rect.width * 0.5;
      const cy = rect.top + rect.height * 0.5;
      const frameTimes: number[] = [];

      for (let i = 0; i < 100; i++) {
        const t0 = performance.now();
        canvas.dispatchEvent(
          new WheelEvent("wheel", {
            deltaY: i % 2 === 0 ? -40 : 40,
            clientX: cx,
            clientY: cy,
            bubbles: true,
            cancelable: true,
          }),
        );
        canvas.dispatchEvent(
          new MouseEvent("mousemove", {
            clientX: cx + ((i % 20) - 10) * 3,
            clientY: cy + ((i % 15) - 7) * 3,
            bubbles: true,
          }),
        );
        await new Promise<void>((resolve) => requestAnimationFrame(() => resolve()));
        frameTimes.push(performance.now() - t0);
      }

      const sorted = [...frameTimes].sort((a, b) => a - b);
      const meanMs = frameTimes.reduce((a, b) => a + b, 0) / frameTimes.length;
      const p95Ms = sorted[Math.min(sorted.length - 1, Math.floor(sorted.length * 0.95))];
      return { meanMs, p95Ms };
    });
    expect(benchResult.meanMs).toBeLessThan(8.0);
    expect(benchResult.p95Ms).toBeLessThan(8.0);

    // 3. Switch topology to Linear via strip pill (Map becomes Linear), then across Sequence, Gel, History, and 3D Mol*
    await page.locator('[data-action="toggle-topology"]').click();
    await expect(page.locator(".nkl-linear-viewer canvas.nkl-canvas")).toBeVisible();
    await expect(page.locator(".nkl-linear-viewer .nkl-inline-status")).toContainText("5,400 total");
    await page.locator('[data-action="toggle-topology"]').click();
    await expect(page.locator(".nkl-circular-viewer canvas.nkl-canvas")).toBeVisible();

    await page.getByRole("button", { name: "Virtual Gel" }).click();
    await expect(page.locator(".nkl-gel-viewer canvas.nkl-canvas")).toBeVisible();
    await page.getByRole("button", { name: "Run Digest Tool" }).click();
    await expect(page.locator(".nkl-gel-viewer .nkl-inline-status")).toContainText("Digest OK", {
      timeout: 10_000,
    });

    await page.getByRole("button", { name: "History DAG" }).click();
    await expect(page.locator('.nkl-dag-node[data-op="op_0001"]')).toBeVisible();
    await expect(page.locator('.nkl-dag-node[data-op="op_0002"]')).toHaveClass(/is-head/);
    await page.locator('.nkl-dag-node[data-op="op_0001"]').click();
    await expect(page.locator(".nkl-history-viewer .nkl-inline-status")).toContainText(
      "Checked out op_0001",
    );
    await page.locator('.nkl-dag-node[data-op="op_0002"]').click();
    await expect(page.locator(".nkl-history-viewer .nkl-inline-status")).toContainText(
      "Checked out op_0002",
    );

    // 4. Verify 3D Mol* pane (single-pane) and 3D -> 1D sync, then Sequence & Translation 1D -> 3D sync
    await page.getByRole("button", { name: "3D Structure (Mol*)" }).click();
    const molstarCanvas = page.locator(".nkl-molstar-viewer canvas.nkl-canvas");
    await expect(molstarCanvas).toBeVisible();
    const molBox = await molstarCanvas.boundingBox();
    expect(molBox).not.toBeNull();
    if (molBox) {
      let picked3d = false;
      for (const fx of [0.5, 0.45, 0.55, 0.4, 0.6, 0.35, 0.65]) {
        for (const fy of [0.5, 0.45, 0.55, 0.4, 0.6]) {
          await page.mouse.click(molBox.x + molBox.width * fx, molBox.y + molBox.height * fy);
          const statusTxt = await page
            .locator(".nkl-molstar-viewer .nkl-inline-status")
            .textContent();
          if (statusTxt && statusTxt.startsWith("Picked ")) {
            picked3d = true;
            break;
          }
        }
        if (picked3d) {
          break;
        }
      }
      expect(picked3d).toBe(true);
      await expect(page.locator(".nkl-status-strip")).toContainText("A:");
      await expect(page.locator(".nkl-status-strip")).not.toContainText("Selection: none");
    }

    await page.getByRole("button", { name: "Sequence & Translation" }).click();
    await expect(page.locator(".nkl-seq-editor .nkl-seq-row").first()).toBeVisible();

    // 1D -> 3D: scroll Sequence & Translation into coding span [600..1320) and click a base
    await page.locator(".nkl-seq-scroll").evaluate((el) => {
      el.scrollTop = 9 * 99;
    });
    const fwdBases = page.locator(".nkl-seq-fwd .nkl-seq-bases").first();
    await expect(fwdBases).toBeVisible();
    const fwdBox = await fwdBases.boundingBox();
    expect(fwdBox).not.toBeNull();
    if (fwdBox) {
      await page.mouse.click(fwdBox.x + fwdBox.width * 0.25, fwdBox.y + fwdBox.height * 0.5);
      await expect(page.locator(".nkl-seq-sel")).toBeVisible();
      await expect(page.locator(".nkl-status-strip")).toContainText("A:");
    }

    // 5. Live Fred prompt streaming step cards, Stop button, and Revert button
    const promptInput = page.locator(".nkl-fred-textarea");
    const sendBtn = page.getByRole("button", { name: "Send", exact: true });
    const stopBtn = page.getByRole("button", { name: "Stop", exact: true });
    const revertBtn = page.getByRole("button", { name: "Revert", exact: true });

    await promptInput.fill("Insert EcoRI site GAATTC at position 10");
    await sendBtn.click();
    const confirmBtn = page.getByRole("button", { name: "Confirm & Run" });
    if (await confirmBtn.isVisible()) {
      await confirmBtn.click();
    }

    await expect(page.locator(".nkl-step-card").first()).toBeVisible({ timeout: 15_000 });
    await expect(page.locator(".nkl-step-card .nkl-step-badge.is-ok").first()).toBeVisible({
      timeout: 15_000,
    });
    await expect(revertBtn).toBeEnabled({ timeout: 15_000 });

    // Exercise Stop button on a subsequent streaming prompt
    await promptInput.fill("Summarize all features slowly");
    await sendBtn.click();
    if (await stopBtn.isEnabled()) {
      await stopBtn.click();
    }

    // Exercise One-Click Revert button
    await revertBtn.click();
    await expect(page.locator(".nkl-fred-msg.is-system").last()).toContainText("Reverted", {
      timeout: 10_000,
    });
  });
});
