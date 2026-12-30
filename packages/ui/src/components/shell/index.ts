// Public barrel exports for NuklAIn Workbench shell components and pure helpers.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

export {
  escapeHtml,
  executeMenuAction,
  MenuBar,
  WORKBENCH_MENUS,
} from "./menu_bar.ts";
export type {
  FredDockMode,
  MenuActionId,
  MenuBarOptions,
  MenuEntrySpec,
  MenuExecutionContext,
  MenuGroupSpec,
} from "./menu_bar.ts";

export {
  buildCommandPaletteItems,
  CommandPaletteModal,
  filterCommandPaletteItems,
  highlightMatchHtml,
} from "./command_palette.ts";
export type { PaletteItem } from "./command_palette.ts";

export {
  FileExplorerSidebar,
  fileToBase64,
  groupWorkspaceFiles,
  readBlobAsBase64,
  uploadSequenceFile,
} from "./file_explorer.ts";
export type { WorkspaceFolderGroup } from "./file_explorer.ts";

export {
  FileDialogsModal,
  isUnsafeSavePath,
  saveActiveConstructToPath,
} from "./file_dialogs.ts";
export type { SavePathCheck } from "./file_dialogs.ts";

export { HelpModal, renderMarkdownSafe } from "./help_modal.ts";

export { formatUiConfigTomlPreview, UiSettingsModal } from "./settings_modal.ts";
export type { SettingsTabId } from "./settings_modal.ts";
