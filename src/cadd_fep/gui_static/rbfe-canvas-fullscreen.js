/** Expand the same editor so drafts, selection, and the camera stay live. */
export function connectFullscreen(workspace, button, signal) {
  const dialog = document.createElement('dialog');
  dialog.className = 'rbfe-fullscreen-dialog';
  dialog.setAttribute('aria-label', 'Ligand network');
  const placeholder = document.createComment('Network workspace position');
  const isNative = () => document.fullscreenElement === workspace;
  const expanded = () => isNative() || dialog.open;
  let changing = false;

  function update() {
    const active = expanded();
    workspace.classList.toggle('rbfe-workspace-expanded', active);
    button.textContent = active ? 'Exit full screen' : 'Full screen';
  }

  function restore() {
    if (placeholder.parentNode) placeholder.replaceWith(workspace);
    dialog.remove();
    update();
    if (!signal.aborted) button.focus({ preventScroll: true });
  }

  function expandInDialog() {
    workspace.before(placeholder);
    dialog.append(workspace);
    document.body.append(dialog);
    dialog.showModal();
    update();
    button.focus({ preventScroll: true });
  }

  async function toggle() {
    if (changing) return;
    changing = true;
    try {
      if (dialog.open) {
        dialog.close();
      } else if (isNative()) {
        await document.exitFullscreen();
      } else {
        if (document.fullscreenEnabled && workspace.requestFullscreen) {
          try {
            await workspace.requestFullscreen();
            if (signal.aborted && isNative()) await document.exitFullscreen();
            return;
          } catch {
            // Embedded workbenches can disallow native full screen.
          }
        }
        if (!signal.aborted) expandInDialog();
      }
    } finally {
      changing = false;
    }
  }

  button.addEventListener('click', () => void toggle(), { signal });
  dialog.addEventListener('close', restore, { signal });
  document.addEventListener('fullscreenchange', update, { signal });
  update();

  return () => {
    if (isNative()) void document.exitFullscreen().catch(() => {});
    if (dialog.open) dialog.close();
    restore();
  };
}
