// Entry point: registers lazily loaded pages, sets the footer mode text and starts the router.
import { start, lazy, route, app, isStatic, $ } from './core.js';

const PAGES = {
  'home.js': ['home'], 'data.js': ['data'], 'expansion.js': ['expansion'], 'rates.js': ['rates'],
  'traits.js': ['traits'], 'enrichment.js': ['enrichment'], 'plots.js': ['plots'], 'reference.js': ['reference'],
  'about.js': ['about'],
};
lazy(Object.fromEntries(Object.entries(PAGES).flatMap(([file, names]) => names.map(n => [n, () => import('./' + file)]))));
route('notfound', () => { app().innerHTML = '<h1>Not found</h1><p><a href="#/">Back to the start</a></p>'; });

$('#mode').textContent = isStatic()
  ? 'static site: analyses run in your browser (JS port, checked against the Python toolkit)'
  : 'local app: analyses run in the Python toolkit';
start();
