---
layout: simple
content_max_width: 1400px
myst:
  html_meta:
    description: Answer a few questions and copy a ready-to-run microcosm command, params.yaml or Nextflow config.
---

# Command builder

```{raw} html
<p class="mcb-lead">Pick what you want to run, point to your files and databases, and copy the command. Only the
settings you change are written out; everything else keeps the pipeline default.</p>
<div id="mcb" class="mcb" data-state="loading">
  <noscript>The command builder needs JavaScript. Without it, see the <a href="../cookbook/">Cookbook</a> and the
  <a href="../../reference/parameters/">Parameters</a> list.</noscript>
  <p class="mcb-loading">Loading the parameter list…</p>
</div>
```

The **version** picker (top of "Your run", and "Where it runs") sets `-r` in the command, `params.yaml` and config.
The latest release is chosen for new runs; a command, file or link made for an older release keeps its version, so it
still runs the same way after a new release. When an older release is chosen, the builder lists what newer releases
fixed, and leaves out any parameter that release does not have. Beta releases are marked and never chosen for you,
except when you ask for something only the beta can do, such as long reads.

