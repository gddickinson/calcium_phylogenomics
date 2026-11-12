// About page: what the toolkit is, how to run the desktop GUI and this web app, what the web version covers, credits.
import { route, app, isStatic } from './core.js';

route('about', () => {
  app().innerHTML = `<h1>About</h1>
    <p class="lead">Calcium Phylogenomics is a Python toolkit for studying how plant Ca²⁺ signalling gene families (channels,
      pumps, sensors, signalling enzymes) evolved: managing species and genomes, reading OrthoFinder orthogroups, and testing
      gene-family expansion, clade-specific patterns, birth-death rates, trait correlations and functional enrichment.</p>
    <div class="callout illus" role="note"><b>Status.</b> The repository contains the analysis code, a desktop GUI and an
      illustrative example only. It holds no genome-scale results; the README's “expected results” are hypotheses the
      toolkit is meant to test, and every example number is illustrative.</div>
    <h2>This web app</h2>
    <p>Each analysis page runs the toolkit's own functions (src/gene_family_evolution.py, src/orthology.py) on the dataset
      chosen on the Data page. ${isStatic()
        ? 'On this static site they run in your browser, in a JavaScript port that the test suite checks against the Python code and scipy (agreement to about 1e-13 on the test cases). Your data stay in your browser.'
        : 'In the local app they run in Python.'}</p>
    <p>Not on the web: running OrthoFinder itself, BLAST reciprocal-best-hit orthology, and the GUI's report/export
      buttons. Those need the Python toolkit and its external tools.</p>
    <h2>Run it</h2>
    <h3>Desktop GUI</h3><pre>pip install -r requirements.txt
python launch_gui.py</pre>
    <h3>Example workflow (illustrative CPK example)</h3><pre>python examples/example_workflow.py</pre>
    <h3>This web app, locally</h3><pre>pip install -r requirements-web.txt
python run_web.py          # http://127.0.0.1:8207</pre>
    <h2>Credits</h2>
    <p>Methods build on OrthoFinder (Emms &amp; Kelly 2019), the 1000 Plants (1KP) initiative, the Phytozome database and
      the plant Ca²⁺ signalling literature (README, Acknowledgments). MIT licence. Built with AI assistance from Claude (Anthropic).</p>
    <p><a href="https://github.com/gddickinson/calcium_phylogenomics">Source on GitHub</a></p>`;
});
