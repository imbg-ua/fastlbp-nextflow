#!/usr/bin/env python3

import os

import fire
import pandas as pd
from jinja2 import Environment, FileSystemLoader

import plotting_utils as pt
import workflow_utils as ut


def params_str_to_list_of_dicts(params_str: str) -> str:
    # in metadata tsv semicolons are used instead of commas
    params_str = params_str.replace(';', ',')
    steps = params_str.split('/') # separates pipeline steps
    steps = list(map(lambda x: ut.parse_params_str(x), steps))
    return steps

def parse_metadata(tsv: str) -> pd.DataFrame:
    dat = pd.read_csv(tsv, sep='\t')
    for column in dat.columns:
        dat[f'{column}'] = dat[f'{column}'].astype('string')

    dat['parameters_list_of_dicts'] = dat['parameters'].apply(params_str_to_list_of_dicts)
    return dat


# TODO: use dataclass
def get_runs_data(outdir: str, dimred_outname: str="embeddings.npy",
                  clustering_outname: str="clustering_labels.npy",
                  patchimg_outname: str="patch_labels.npy"):
    # TODO: remove hardcoded values
    hash_runs = []
    umap_runs = []
    hdbscan_runs = []
    patchimg_runs = []

    for run_dir in os.listdir(outdir):
        if os.path.isdir(abs_run_dir := os.path.join(outdir, run_dir)):
            hash_runs.append(run_dir)
            umap_runs.append(os.path.join(abs_run_dir, dimred_outname))
            hdbscan_runs.append(os.path.join(abs_run_dir, clustering_outname))
            patchimg_runs.append(os.path.join(abs_run_dir, patchimg_outname))

    res_dict = { 
        'hash': hash_runs,
        'dimred': umap_runs,
        'clustering': hdbscan_runs,
        'patch_img': patchimg_runs
    }

    return pd.DataFrame(res_dict, dtype='string')

def process_outdir(outdir: str, metadata_tsv: str='hash_to_combination.tsv', plots_backend: str='plotly') -> pd.DataFrame:
    runs_data = get_runs_data(outdir)

    metadata_abs_path = os.path.join(outdir, metadata_tsv)
    metadata = parse_metadata(metadata_abs_path)

    # contains hash, paths to the output files and params dict
    runs_info = runs_data.merge(metadata, on='hash')

    runs_info['dimred_html'] = runs_info.apply(lambda dat: pt.dimred_2D_html(dat.dimred, dat.clustering, backend=plots_backend), axis=1)
    runs_info['patchimg_html'] = runs_info.apply(lambda dat: pt.img_html(dat.patch_img, backend=plots_backend), axis=1)


    # TODO: hardcoded values
    # essential_info = runs_info[['hash', 'dimred_html', 'patchimg_html', 'parameters_list_of_dicts']]

    return runs_info

def _run_summary(runs_info: pd.DataFrame, class_mapping_csv: str = '') -> pd.DataFrame:
    """One row per run: hash, compact parameters, number of clusters / patches and mean matched Jaccard."""
    import numpy as np
    rows = []
    for r in runs_info.itertuples():
        row = {'run': r.hash[:10], 'parameters': ' / '.join(
            ', '.join(f'{k}={v}' for k, v in step.items()) for step in r.parameters_list_of_dicts)}
        try:
            labels = np.load(r.clustering)
            row['clusters'] = int(len(np.unique(labels[labels >= 0])))
            row['noise patches'] = int((labels < 0).sum())
            row['patches'] = int(labels.size)
        except Exception:  # missing/unreadable outputs do not break the report
            pass
        csv = os.path.join(os.path.dirname(str(r.clustering)), class_mapping_csv) if class_mapping_csv else ''
        if csv and os.path.exists(csv):
            jac = pd.read_csv(csv)
            row['mean matched Jaccard'] = float(jac['max_Jacc'].mean())
            row['best class Jaccard'] = float(jac['max_Jacc'].max())
        rows.append(row)
    return pd.DataFrame(rows)


def render_template(img_path: str, runs_info: pd.DataFrame,
                    annot_path: str = '', integer_annot_path: str = '',
                    annot_legend_path: str = '',
                    class_mapping_csv: str = '',
                    plots_mpl_cmap: str = 'omer_colours',
                    plots_backend: str = 'plotly',
                    template: str = 'report_base.html.jinja',
                    title: str = 'fastLBP pipeline run report') -> str:
    import datetime as dt
    import html as html_lib

    import report_style as rs

    pipeline_bin_dir = os.path.dirname(os.path.abspath(__file__))
    env = Environment(loader=FileSystemLoader(pipeline_bin_dir))
    template = env.get_template(template)

    # downscaled image (+ annotation)
    img = pt.img_downscaled_html(img_path, backend=plots_backend)
    annot = pt.img_downscaled_html(annot_path, backend=plots_backend) if annot_path else None

    annot_legend_dict = None
    if annot_legend_path:
        annot_legend_dict = pt.read_annotation_legend(annot_legend_path,
                                                      class_value_column='color_indices',
                                                      class_name_column='region_names')

    jaccard_grid_html = None
    if class_mapping_csv and integer_annot_path:
        jaccard_grid = pt.plot_jaccard_grid(img_path, integer_annot_path, runs_info['patch_img'].values.tolist(),
                                            runs_info['hash'].values.tolist(), annot_legend_dict,
                                            class_mapping_csv=class_mapping_csv, cmap=plots_mpl_cmap)
        jaccard_grid_html = pt.mpl_figure_to_html(jaccard_grid, close=True)

    summary = _run_summary(runs_info, class_mapping_csv if integer_annot_path else '')
    image = ut.read_img(img_path)

    # --- sections --- #
    tiles = [rs.stat_tile('Runs', len(runs_info), 'parameter combinations'),
             rs.stat_tile('Image', '×'.join(map(str, image.shape[:2])), f'{image.shape[2] if image.ndim == 3 else 1} channel(s)')]
    if 'clusters' in summary:
        tiles.append(rs.stat_tile('Clusters per run', f'{summary["clusters"].min()}–{summary["clusters"].max()}',
                                  'range over runs'))
    if 'mean matched Jaccard' in summary:
        best = summary.sort_values('mean matched Jaccard', ascending=False).iloc[0]
        tiles.append(rs.stat_tile('Best mean matched Jaccard', float(best['mean matched Jaccard']), f'run {best["run"]}'))
    sections = []
    figs = f'<div class="grid2"><div class="card"><h3>Image</h3>{img}</div>'
    if annot is not None:
        figs += f'<div class="card"><h3>Annotation</h3>{annot}</div>'
    figs += '</div>'
    sections.append({'id': 'overview', 'title': 'Overview', 'html': f'<div class="tiles">{"".join(tiles)}</div>{figs}',
                     'lead': 'Unsupervised segmentation of the image with LBP features, dimensionality reduction and '
                             'clustering for every parameter combination.'})

    runs_html = rs.df_table(summary, table_id='runs')
    if 'mean matched Jaccard' in summary and len(summary) > 1:
        srt = summary.sort_values('mean matched Jaccard', ascending=False)
        runs_html += rs.svg_hbar(srt['run'], srt['mean matched Jaccard'], vmin=0, vmax=1,
                                 title='Mean Jaccard of greedily matched annotation classes and clusters')
    sections.append({'id': 'runs-overview', 'title': 'Runs overview', 'html': runs_html,
                     'lead': 'All runs at a glance. Click a column header to sort.'})
    if jaccard_grid_html is not None:
        sections.append({'id': 'grid', 'title': 'Grid view summary', 'html': f'<div class="card">{jaccard_grid_html}</div>',
                         'lead': 'Runs ranked by the Jaccard score of the greedy cluster-to-annotation matching.'})

    cards = []
    for i, r in enumerate(runs_info.itertuples()):
        params = ''.join(
            f'<h4>step {k + 1}</h4><dl class="kv">' +
            ''.join(f'<dt>{html_lib.escape(str(key))}</dt><dd>{html_lib.escape(str(val))}</dd>' for key, val in step.items()) +
            '</dl>' for k, step in enumerate(r.parameters_list_of_dicts))
        srow = summary.iloc[i].to_dict()
        chips = ''.join(f'<span class="chip">{html_lib.escape(k)}: {rs.fmt(v)}</span>' for k, v in srow.items()
                        if k in ('clusters', 'mean matched Jaccard'))
        cards.append(f'<details class="card" {"open" if i == 0 else ""}><summary>Run {html_lib.escape(r.hash)}{chips}</summary>'
                     f'<div class="grid2"><div>{params}</div><div></div></div>'
                     f'<div class="grid2"><div><h4>embedding</h4>{r.dimred_html}</div>'
                     f'<div><h4>segmentation</h4>{r.patchimg_html}</div></div></details>')
    sections.append({'id': 'runs', 'title': 'Runs', 'html': ''.join(cards),
                     'lead': 'Parameters, 2D embedding coloured by cluster and the resulting patch segmentation of every run.'})

    return template.render(title=title, subtitle='grid search report',
                           description=f'{os.path.basename(img_path)} · {len(runs_info)} runs',
                           chips=[f'backend: {plots_backend}'], nav=[{'id': s['id'], 'title': s['title']} for s in sections],
                           sections=sections, css=rs.CSS, js=rs.JS,
                           generated=dt.datetime.now().strftime('%Y-%m-%d %H:%M'), version='')


# TODO: add other default parameters
def create_report(outdir: str, img_path: str, 
                  metadata_tsv: str='hash_to_combination.tsv',
                  annot_path: str='', 
                  integer_annot_path: str='',
                  annot_legend_path: str='',
                  class_mapping_csv: str='',
                  template: str='report_base.html.jinja',
                  plots_mpl_cmap: str='omer_colours',
                  plots_backend: str='plotly',
                  savefile: str='report.html') -> None:
    
    runs_info = process_outdir(outdir, metadata_tsv, plots_backend=plots_backend)
    report_html = render_template(img_path=img_path, runs_info=runs_info, 
                                  annot_path=annot_path, integer_annot_path=integer_annot_path,
                                  class_mapping_csv=class_mapping_csv, 
                                  annot_legend_path=annot_legend_path, 
                                  plots_mpl_cmap=plots_mpl_cmap,
                                  plots_backend=plots_backend,
                                  template=template)

    with open(savefile, 'w') as f:
        f.write(report_html)

if __name__ == '__main__':
    fire.Fire(create_report)