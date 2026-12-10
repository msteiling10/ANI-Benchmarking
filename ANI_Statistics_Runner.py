import itertools
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
import seaborn as sns

# ==============================================================================
# CONFIGURATION — Edit your output folder name and benchmark settings here
'''I would suggest small bins to begin with, anything greater than 0.005 makes data on peak 
due to how ani values act within a species. For the hist min and max, start with a tight range skewed to 100.
For "self pairs" this is when a subsample is compared directly to itself, and would likely skew the data to higher
results. Deduplicating unordered pairs refers to comparing A-->B but not comparing B-->A. This method is being debated, 
heuristic algorithms should theoretically produce different, but hopefully similar values.'''
# ==============================================================================
OUTPUT_DIR = "Neisseria_gonorrhoeae_benchmark"
CSV_PATH = "Neisseria_gonorrhoeae_benchmark_summary_dec6.csv"
BIN_WIDTH = 0.005
HIST_X_MIN = 98
HIST_X_MAX = 100.0
EXCLUDE_SELF_PAIRS = True
DEDUPLICATE_UNORDERED_PAIRS = True
# ==============================================================================

#overall beginning of loading in data, pulls from config above
def analyze_and_pivot_benchmarks(
    csv_path=CSV_PATH,
    output_dir=OUTPUT_DIR,
    exclude_self_pairs=EXCLUDE_SELF_PAIRS,
    deduplicate_unordered_pairs=DEDUPLICATE_UNORDERED_PAIRS,
    bin_width=BIN_WIDTH,
    hist_x_min=HIST_X_MIN,
    hist_x_max=HIST_X_MAX,
):
  print(f"Loading benchmark data from {csv_path}...") #print statement to let you know progress
  if not os.path.exists(csv_path):
    print(
        f"Error: Could not find {csv_path}. Make sure the file exists in the" #error message
        " directory."
    )
    return

  # Create target output directory if it does not already exist
  os.makedirs(output_dir, exist_ok=True) 
  print(f"Saving all generated files to folder: {output_dir}/")

  def out_path(filename):
    return os.path.join(output_dir, filename) #outfiles should go to the output directory 

  df = pd.read_csv(csv_path) #read in dataframe from csv 
 
  # Convert raw Mash distance (metric_extra) directly into a percentage
  # MASH operates from 0-1 rather than % , this converts that number to a percentage for easier comparisons
  if "metric_extra" in df.columns:
    mash_mask = df["tool"].astype(str).str.lower() == "mash"
    df.loc[mash_mask, "ani"] = (1.0 - df.loc[mash_mask, "metric_extra"]) * 100.0

  # Normalize tool names slightly while keeping clean display labels, not needed but looks nicer 
  tool_name_map = {
      "fastani": "FastANI",
      "skani": "skani",
      "mash": "Mash",
  }
  df["tool_clean"] = ( #update the dataframes with the new names 
      df["tool"]
      .astype(str)
      .str.strip()
      .map(lambda x: tool_name_map.get(x.lower(), x))
  )

  # Extract genome ID and subsample label from file paths
  # Layout: ./results/<genome_id>/assemble/<subsample_id>/contigs.fasta
  # this follows the results of the ANI pipeline
  def extract_genome_id(path_str): #start pullling ids 
    parts = [p for p in str(path_str).replace("\\", "/").split("/") if p] #for part of path, split by /
    if len(parts) >= 4: #there should be 4 parts of the path 
      return parts[-4]
    return parts[-2] if len(parts) >= 2 else str(path_str)

  def extract_subsample_label(path_str): #grab the subsample id 
    parts = [p for p in str(path_str).replace("\\", "/").split("/") if p]
    return parts[-2] if len(parts) >= 2 else str(path_str)

  df["query_genome"] = df["sample"].apply(extract_genome_id) #ANI runs on query and ref, split data
  df["ref_genome"] = df["reference"].apply(extract_genome_id) 
  df["query_subsample"] = df["sample"].apply(extract_subsample_label)
  df["ref_subsample"] = df["reference"].apply(extract_subsample_label)

  df["comparison_type"] = np.where(
      df["query_genome"] == df["ref_genome"],
      "Intra-genome", #intra is subsample to its companions
      "Inter-genome", #inter is subsamples to the other genome's subsamples 
  )
  df["is_self_pair"] = df["query_subsample"] == df["ref_subsample"] #if matching it is self comparisons 

  pair_sorted = np.sort( #sort them out by a-->b
      df[["query_subsample", "ref_subsample"]].to_numpy(), axis=1
  )
  df["unordered_pair"] = [f"{a}__{b}" for a, b in pair_sorted]

  # Filter dataframe for statistical summaries & plotting
  analysis_df = df.dropna(subset=["ani"]).copy()
  if exclude_self_pairs:
    analysis_df = analysis_df[~analysis_df["is_self_pair"]].copy()

  if deduplicate_unordered_pairs: #we don't wamt to keep b-->a just a-->b
    analysis_df = analysis_df.sort_values(
        ["tool_clean", "unordered_pair", "sample", "reference"]
    ).drop_duplicates(subset=["tool_clean", "unordered_pair"]) #no duplicates 

  ordered_tools = ["FastANI", "skani", "Mash"] #tools in a certain order
  present_tools = [
      t for t in ordered_tools if t in set(df["tool_clean"].unique()) #use the new names 
  ]

  #Print & Export Summary Statistics
  print(
      "\n--- ANI Summary Statistics by Tool & Comparison Type"
      " (Non-self pairs) ---" #reports the comparisons of the ANI
  )
  ani_summary = (
      analysis_df.groupby(["tool_clean", "comparison_type"])["ani"]
      .agg(
          Count="count", #total
          Mean_ANI="mean", 
          Median_ANI="median",
          IQR=lambda s: np.percentile(s, 75) - np.percentile(s, 25), #interquartile ranges 
          Std_Dev="std",
          Min_ANI="min",
          Max_ANI="max",
      )
      .reset_index() 
  )
  print(ani_summary.to_string(index=False)) #print them to the terminal
  ani_summary.to_csv(out_path("ani_summary_by_tool_and_type.csv"), index=False) #nice ani summary by tool

  #Export Min, Max, Average (Mean), and Std Dev of ANI by Tool as CSV & Table Graphic
  ani_tool_stats = (
      analysis_df.groupby("tool_clean")["ani"]
      .agg(
          Count="count",
          Min_ANI="min",
          Max_ANI="max",
          Mean_ANI="mean",
          Std_Dev="std",
      )
      .reset_index()
  )
  ani_tool_stats = ( #index by tool
      ani_tool_stats.set_index("tool_clean")
      .reindex(
          [t for t in ordered_tools if t in ani_tool_stats["tool_clean"].values]
      )
      .dropna(how="all")
      .reset_index()
  )
  if not ani_tool_stats.empty: #if empty to the N/A label
    formatted_ani_stats = ani_tool_stats.copy()
    for col in ["Min_ANI", "Max_ANI", "Mean_ANI", "Std_Dev"]:
      formatted_ani_stats[col] = formatted_ani_stats[col].map(
          lambda v: f"{v:.4f}" if pd.notna(v) else "N/A"
      )
    formatted_ani_stats.to_csv(
        out_path("ani_min_max_avg_std_by_tool.csv"), index=False
    )

    fig_height = max(2.8, 0.55 * len(formatted_ani_stats) + 1.4) #plot out the statistics as the table
    fig, ax = plt.subplots(figsize=(10.5, fig_height))
    ax.axis("off")
    ax.axis("tight")

    ani_tbl = ax.table( #makes the table
        cellText=formatted_ani_stats.values, #nicer formatting pulled to the cell
        colLabels=formatted_ani_stats.columns,
        loc="center", #center justify 
        cellLoc="center",
    )
    ani_tbl.auto_set_font_size(False) #table set font
    ani_tbl.set_fontsize(9.5) 
    ani_tbl.scale(1.1, 1.5)

    for key, cell in ani_tbl.get_celld().items():
      if key[0] == 0:
        cell.set_facecolor("#4c72b0") #AI debugging set this to a hex code but you could just do "blue"
        cell.set_text_props(color="white", weight="bold") #vs code shows a little color box for the hex which is fun

    plt.title(
        "ANI Summary by Tool (Min, Max, Average, and Std Dev)", #plot title
        fontsize=12,
        fontweight="bold",
        pad=14,
    )
    plt.savefig( #save our new fig
        out_path("ani_min_max_avg_std_table.png"),
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()
    print(
        "Saved ANI summary table graphic to"
        f" {out_path('ani_min_max_avg_std_table.png')}" #save to the outfile
    )

  # Within-genome subsample variability across genomes
  print("\n--- Within-Genome Subsample ANI Spread (Intra-genome pairs) ---")
  intra_df = analysis_df[analysis_df["comparison_type"] == "Intra-genome"]
  if not intra_df.empty:
    genome_spread = (
        intra_df.groupby(["tool_clean", "query_genome"])["ani"]
        .agg(
            N_Pairs="count",
            Mean_ANI="mean",
            Median_ANI="median",
            Std_Dev="std",
            Min_ANI="min",
            Max_ANI="max",
        )
        .reset_index()
    )
    print(genome_spread.to_string(index=False))
    genome_spread.to_csv(
        out_path("within_genome_subsample_spread.csv"), index=False
    )

  # Execution time summary exported as CSV and visual graphic
  if "time_taken_sec" in df.columns:
    print("\n--- Execution Time Summary by Tool (Raw rows) ---") #print statement just means its running
    time_summary = (
        df.groupby("tool_clean")["time_taken_sec"]
        .agg(
            Runs="count",
            Min_Time_Sec="min",
            Max_Time_Sec="max",
            Average_Time_Sec="mean",
            Median_Time_Sec="median",
            Total_Time_Sec="sum",
        )
        .reset_index()
    )
    time_summary = (
        time_summary.set_index("tool_clean")
        .reindex(
            [t for t in ordered_tools if t in time_summary["tool_clean"].values]
        )
        .dropna(how="all")
        .reset_index()
    )
    print(time_summary.to_string(index=False))
    time_summary.to_csv(out_path("execution_time_summary.csv"), index=False)
    print(
        "Saved execution time summary table to"
        f" {out_path('execution_time_summary.csv')}"
    )

    fig, ax = plt.subplots(figsize=(10.5, 4.8)) #nice time subplots 
    y_pos = np.arange(len(time_summary))
    time_colors = {
        "FastANI": "blue", 
        "skani": "green",
        "Mash": "orange",
    }

    max_overall = max(time_summary["Max_Time_Sec"].max(), 1e-6) #find max time
    ax.set_xlim(0, max_overall * 1.35)

    for idx, row in time_summary.iterrows(): 
      tool_label = row["tool_clean"]
      min_t = row["Min_Time_Sec"]
      avg_t = row["Average_Time_Sec"]
      max_t = row["Max_Time_Sec"]
      c = time_colors.get(tool_label, "#4c72b0") #another AI thing, again this can just be blue

      ax.plot(
          [min_t, max_t],
          [idx, idx],
          color=c,
          linewidth=6,
          alpha=0.35,
          solid_capstyle="round",
          label="Min–Max Range" if idx == 0 else "", #makes a nice range plot
      )
      ax.scatter(
          [min_t],
          [idx],
          color=c,
          marker="|",
          s=180,
          linewidths=2.2,
          label="Min" if idx == 0 else "",
      )
      ax.scatter(
          [max_t],
          [idx],
          color=c,
          marker="|",
          s=180,
          linewidths=2.2,
          label="Max" if idx == 0 else "",
      )
      ax.scatter(
          [avg_t],
          [idx],
          color=c,
          marker="o",
          s=95,
          edgecolor="black",
          zorder=4,
          label="Average (Mean)" if idx == 0 else "", #lines like this print stats to the graph
      )

      ax.text(
          max_t + max_overall * 0.02,
          idx,
          f"Min: {min_t:.2f}s | Avg: {avg_t:.2f}s | Max: {max_t:.2f}s",
          va="center",
          ha="left",
          fontsize=9,
          fontweight="bold",
          color="#222222", #line coloring for the graph 
      )

    ax.set_yticks(y_pos)
    ax.set_yticklabels(
        time_summary["tool_clean"], fontsize=10, fontweight="bold"
    )
    ax.invert_yaxis()
    ax.set_xlabel("Execution Time (seconds)") #x axis 
    ax.set_title(
        "Execution Time Summary by Tool (Min, Average, and Max)", #title
        fontsize=12,
        fontweight="bold",
        pad=14,
    )
    ax.grid(axis="x", linestyle="--", alpha=0.45)
    ax.legend(loc="lower right", frameon=True)
    plt.tight_layout()
    plt.savefig(out_path("execution_time_summary_graphic.png"), dpi=300)
    plt.close()
    print(
        "Saved execution time graphic to"
        f" {out_path('execution_time_summary_graphic.png')}"
    )

  #Generate and Save Square Matrices for Individual Subsamples & Genome Medians
  '''this chunk makes 3d matrices for the genome tools, pivot tables '''
  print("\n--- Generating Subsample & Genome-Level Matrices ---")
  for tool_name in present_tools:
    tool_raw = df[df["tool_clean"] == tool_name].copy()
    if tool_raw.empty:
      continue

    sub_agg = tool_raw.groupby(
        ["query_subsample", "ref_subsample"], as_index=False
    )["ani"].mean()
    matrix = sub_agg.pivot(
        index="query_subsample", columns="ref_subsample", values="ani"
    )
    all_subsamples = sorted(set(matrix.index) | set(matrix.columns))
    matrix = matrix.reindex(index=all_subsamples, columns=all_subsamples)
    np.fill_diagonal(matrix.values, 100.0)

    matrix_filename = out_path(
        f"{tool_name.lower()}_all_subsamples_matrix.csv" #by tool and overall genome matrices 
    )
    matrix.to_csv(matrix_filename)
    print(
        f"Saved {tool_name} subsample matrix"
        f" ({matrix.shape[0]}x{matrix.shape[1]}) to {matrix_filename}"
    )

    genome_agg = tool_raw.groupby(
        ["query_genome", "ref_genome"], as_index=False
    )["ani"].median()
    g_matrix = genome_agg.pivot(
        index="query_genome", columns="ref_genome", values="ani" #matrix headers and indexing 
    )
    all_genomes = sorted(set(g_matrix.index) | set(g_matrix.columns))
    g_matrix = g_matrix.reindex(index=all_genomes, columns=all_genomes)
    np.fill_diagonal(g_matrix.values, 100.0)

    g_matrix_filename = out_path(
        f"{tool_name.lower()}_genome_median_matrix.csv"
    )
    g_matrix.to_csv(g_matrix_filename)
    print(
        f"Saved {tool_name} genome median matrix"
        f" ({g_matrix.shape[0]}x{g_matrix.shape[1]}) to {g_matrix_filename}"
    )

  #Pivot data for quantitative pairwise tool agreement
  '''lets us do more comparisons by each tool'''
  index_cols = (
      ["unordered_pair", "comparison_type"]
      if deduplicate_unordered_pairs
      else ["query_subsample", "ref_subsample", "comparison_type"]
  )
  pivot_tools = analysis_df.pivot_table(
      index=index_cols,
      columns="tool_clean",
      values="ani",
      aggfunc="mean",
  ).reset_index()

  #Quantitative Tool Agreement Metrics (Overall + Stratified by Comparison Type)
  print(
      "\n--- Quantitative Tool Agreement Metrics & Significance (Overall &"
      " Stratified) ---"
  )
  tools_available = [t for t in ordered_tools if t in pivot_tools.columns]

  subsets = [("All (Non-self)", pivot_tools)]
  for comp_type in ["Intra-genome", "Inter-genome"]: #data needs to be split by inter and intra 
    sub = pivot_tools[pivot_tools["comparison_type"] == comp_type]
    if not sub.empty:
      subsets.append((comp_type, sub))

  metrics_list = [] #init list to hold stat results 
  for subset_label, sub_df in subsets:
    for tool1, tool2 in itertools.combinations(tools_available, 2):
      valid = sub_df.dropna(subset=[tool1, tool2])
      if len(valid) < 2:
        continue

      diff = valid[tool1] - valid[tool2] #helps make bias comparisons such as like -0.002 lower than another tool
      mae = np.mean(np.abs(diff))
      rmse = np.sqrt(np.mean(diff**2))
      mean_bias = np.mean(diff)

      pearson_r, pearson_p = stats.pearsonr(valid[tool1], valid[tool2]) #pearson statistics 
      spearman_rho, spearman_p = stats.spearmanr(valid[tool1], valid[tool2])

      if np.allclose(diff, 0):
        wilcoxon_p = 1.0 #begin wilcoxon statistics 
      else: 
        _, wilcoxon_p = stats.wilcoxon(valid[tool1], valid[tool2])

      metrics_list.append({
          "Subset": subset_label,
          "Tool 1": tool1,
          "Tool 2": tool2,
          "N": len(valid),
          "Bias (T1-T2)": round(float(mean_bias), 4),
          "MAE (%)": round(float(mae), 4), #mean average error, allows us to know how often by what amount disagreement 
          "RMSE (%)": round(float(rmse), 4), #this is going to give extra weight to large descrepinces 
          "Pearson r": round(float(pearson_r), 4),
          "Pearson p": (
              f"{pearson_p:.2e}" if pearson_p > 0 else "< 1e-300" #got to have p values 
          ),
          "Spearman rho": round(float(spearman_rho), 4),
          "Spearman p": (
              f"{spearman_p:.2e}" if spearman_p > 0 else "< 1e-300"
          ),
          "Wilcoxon p": (
              f"{wilcoxon_p:.2e}" if wilcoxon_p > 0 else "< 1e-300"
          ),
      })

  metrics_df = pd.DataFrame(metrics_list) #take all our metrics make a dataframe 
  print(metrics_df.to_string(index=False))
  metrics_df.to_csv(out_path("tool_agreement_metrics.csv"), index=False)
  print(
      "\nSaved agreement metrics table to"
      f" {out_path('tool_agreement_metrics.csv')}"
  )

  #Export Metrics DataFrame as a Clean Table Image
  if not metrics_df.empty:
    fig_height = max(3.5, 0.45 * len(metrics_df) + 1.5)
    fig, ax = plt.subplots(figsize=(15, fig_height))
    ax.axis("off")
    ax.axis("tight")

    table = ax.table(
        cellText=metrics_df.values,
        colLabels=metrics_df.columns,
        loc="center",
        cellLoc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(8.5)
    table.scale(1.15, 1.5)

    for key, cell in table.get_celld().items():
      if key[0] == 0:
        cell.set_facecolor("#4c72b0") #bluuueeeeee
        cell.set_text_props(color="white", weight="bold")

    plt.title(
        "Quantitative Tool Agreement Metrics & Significance",
        fontsize=12,
        fontweight="bold",
        pad=16,
    )
    plt.savefig(
        out_path("tool_agreement_metrics_table.png"),
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()
    print(
        "Saved metrics table image as:"
        f" {out_path('tool_agreement_metrics_table.png')}"
    )

  #Generate Area-Under-the-Curve (Shaded KDE & Shaded Area Histogram) Plots
  '''histogram is going to stay a little more square but Kerrnel density estimate is smooth'''
  print("\n--- Generating Area-Under-the-Curve Distribution Plots ---")
  area_palette = {
      "FastANI": "blue",
      "skani": "green",
      "Mash": "orange",
  }
  x_low = 80.0 if hist_x_min is None else float(hist_x_min)
  x_high = 100.0 if hist_x_max is None else float(hist_x_max)

  # 7a. Shaded KDE Area Plot (split by comparison_type across tools)
  fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4), sharey=False, sharex=False)
  comp_types = ["Intra-genome", "Inter-genome"]

  for ax, comp_type in zip(axes, comp_types):
    sub_comp = analysis_df[analysis_df["comparison_type"] == comp_type]
    valid_series = []

    for tool_name in present_tools:
      vals = (
          sub_comp[sub_comp["tool_clean"] == tool_name]["ani"]
          .dropna()
          .to_numpy(dtype=float)
      )
      color = area_palette.get(tool_name, "blue")
      n_pts = len(vals)
      n_uniq = np.unique(vals).size if n_pts > 0 else 0

      if n_pts >= 2 and n_uniq > 1:
        valid_series.append((tool_name, vals, color))
      else:
        suffix = "no data" if n_pts == 0 else f"n={n_pts}, flat/few pts"
        ax.plot([], [], color=color, linewidth=2.0, label=f"{tool_name} ({suffix})")

    if valid_series:
      all_vals = np.concatenate([v for _, v, _ in valid_series])

      if comp_type == "Intra-genome":
        in_cfg = all_vals[(all_vals >= x_low) & (all_vals <= x_high)]
        if len(in_cfg) >= 2:
          panel_low, panel_high = x_low, x_high
        else:
          v_min, v_max = float(all_vals.min()), float(all_vals.max())
          pad = max((v_max - v_min) * 0.1, 0.05)
          panel_low = max(0.0, v_min - pad)
          panel_high = min(100.0, v_max + pad) #y axis is set to 0-100 because ANI max min
      else:
        v_min, v_max = float(all_vals.min()), float(all_vals.max())
        span = v_max - v_min
        pad = max(span * 0.12, 0.1)
        panel_low = max(0.0, v_min - pad)
        panel_high = min(100.0, v_max + pad)
        if np.isclose(panel_low, panel_high):
          panel_low = max(0.0, v_min - 0.5)
          panel_high = min(100.0, v_max + 0.5)

      x_grid = np.linspace(panel_low, panel_high, 500)
      for tool_name, vals, color in valid_series:
        kde = stats.gaussian_kde(vals)
        y_grid = kde(x_grid)
        ax.plot(
            x_grid,
            y_grid,
            color=color,
            linewidth=2.0,
            label=f"{tool_name} (n={len(vals)})",
        )
        ax.fill_between(x_grid, y_grid, color=color, alpha=0.28)

      ax.set_xlim(panel_low, panel_high)
    else:
      any_pts = sub_comp["ani"].dropna().to_numpy(dtype=float)
      if len(any_pts) > 0:
        p_min, p_max = float(any_pts.min()), float(any_pts.max())
        pad = max((p_max - p_min) * 0.2, 0.5)
        ax.set_xlim(max(0.0, p_min - pad), min(100.0, p_max + pad))
        ax.vlines(
            any_pts,
            ymin=0,
            ymax=0.2,
            colors="red",
            alpha=0.7,
            label="Observed points",
        )
      else:
        ax.set_xlim(0.0, 100.0)

      ax.text(
          0.5,
          0.5,
          f"No {comp_type} pairs found\n(check genome ID parsing)", #this reports issues with inter genomes, had a parsing error
          transform=ax.transAxes,
          ha="center",
          va="center",
          fontsize=9.5,
          color="#444444",
          bbox=dict(
              boxstyle="round,pad=0.4", facecolor="white", edgecolor="grey"
          ),
      )

    ax.set_title(f"{comp_type} Density Area")
    ax.set_xlabel("Calculated ANI / Identity (%)")
    ax.set_ylabel("Density")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.legend(title="Tool", loc="best", fontsize=8.5)

  plt.suptitle(
      "Area-Under-the-Curve ANI Distribution by Tool (Adaptive Axis Fit)", #adaptive axis zooms in/out as needed
      fontsize=13,
      fontweight="bold",
  )
  plt.tight_layout()
  plt.savefig(out_path("ani_tool_area_kde.png"), dpi=300)
  plt.close()
  print(f"Saved shaded KDE area plot as {out_path('ani_tool_area_kde.png')}")

  #Shaded Area Histogram (pair counts under step-filled curve)
  area_bins = np.arange(x_low, x_high + bin_width * 0.5, bin_width)
  plt.figure(figsize=(11, 5.5))
  for tool_name in present_tools:
    sub_tool = (
        analysis_df[analysis_df["tool_clean"] == tool_name]["ani"].dropna()
    )
    in_range = sub_tool[(sub_tool >= x_low) & (sub_tool <= x_high)]
    color = area_palette.get(tool_name, "blue")
    plt.hist(
        in_range,
        bins=area_bins,
        histtype="stepfilled",
        alpha=0.28,
        color=color,
        label=f"{tool_name} (n={len(in_range)})",
    )
    plt.hist(
        in_range,
        bins=area_bins,
        histtype="step",
        linewidth=1.8,
        color=color,
    )

  plt.xlim(x_low, x_high)
  plt.title(
      f"Shaded Area Count Distribution by Tool ({x_low:g}–{x_high:g}%,"
      f" {bin_width}% bins)"
  )
  plt.xlabel("Calculated ANI / Identity (%)")
  plt.ylabel("Number of Comparison Pairs")
  plt.legend(title="Tool")
  plt.grid(axis="y", linestyle="--", alpha=0.4)
  plt.tight_layout()
  plt.savefig(out_path("ani_tool_area_hist.png"), dpi=300)
  plt.close()
  print(f"Saved shaded area count plot as {out_path('ani_tool_area_hist.png')}")

  #Generate Percent-Identity Histograms (Configured X-Axis Range), follows config settings
  print(
      "\n--- Generating Percent Identity Distribution Histograms "
      f"({x_low:g}–{x_high:g}%) ---"
  )
  hist_df = analysis_df[analysis_df["tool_clean"].isin(present_tools)].copy()
  if not hist_df.empty:
    bins = np.arange(x_low, x_high + bin_width * 0.5, bin_width)

    #Overlaid Histogram (Three Colors) lets comparison of all on top of one another
    plt.figure(figsize=(11, 6))
    for tool_name in present_tools:
      sub = hist_df[hist_df["tool_clean"] == tool_name]
      in_range_count = (
          (sub["ani"] >= x_low) & (sub["ani"] <= x_high)
      ).sum()
      color = area_palette.get(tool_name, "blue")
      plt.hist(
          sub["ani"],
          bins=bins,
          histtype="step", #built of rectangles
          linewidth=2.0,
          color=color,
          label=(
              f"{tool_name} (n={in_range_count} in {x_low:g}–{x_high:g}%)"
          ),
      )
      plt.hist(
          sub["ani"],
          bins=bins,
          alpha=0.18,
          color=color,
      )

    plt.xlim(x_low, x_high)
    plt.title(
        f"ANI / Mash Percent Identity Distribution by Tool "
        f"({x_low:g}–{x_high:g}%, {bin_width}% bins)"
    )
    plt.xlabel("Percent Identity / ANI (%)") #ANI values and the adjusted MASH 
    plt.ylabel("Number of Comparison Pairs")
    plt.legend(title="Tool")
    plt.grid(axis="y", linestyle="--", alpha=0.4)
    plt.tight_layout()
    plt.savefig(out_path("ani_identity_overlaid_histogram.png"), dpi=300)
    plt.close()
    print(
        "Saved overlaid histogram to"
        f" {out_path('ani_identity_overlaid_histogram.png')}"
    )

    #Three Separate Subplots Side-by-Side
    n_tools = len(present_tools)
    fig, axes = plt.subplots(
        1, n_tools, figsize=(5.5 * n_tools, 5), sharey=False
    )
    if n_tools == 1:
      axes = [axes]

    for ax, tool_name in zip(axes, present_tools):
      sub = hist_df[hist_df["tool_clean"] == tool_name]
      in_range_sub = sub[(sub["ani"] >= x_low) & (sub["ani"] <= x_high)]
      color = area_palette.get(tool_name, "blue")
      ax.hist(
          sub["ani"],
          bins=bins,
          color=color,
          edgecolor="black",
          linewidth=0.5,
          alpha=0.85,
      )
      if not in_range_sub.empty:
        median_val = in_range_sub["ani"].median()
        ax.axvline(
            median_val,
            color="red",
            linestyle="--",
            linewidth=1.3,
            label=f"Median ({x_low:g}–{x_high:g}%): {median_val:.2f}%",
        )
      ax.set_xlim(x_low, x_high)
      ax.set_title(f"{tool_name} (n={len(in_range_sub)})")
      ax.set_xlabel("Percent Identity / ANI (%)")
      ax.set_ylabel("Number of Comparison Pairs")
      ax.legend(loc="upper left", fontsize=8.5)
      ax.grid(axis="y", linestyle="--", alpha=0.4)

    plt.suptitle(
        f"Percent Identity Distribution per Tool "
        f"({x_low:g}–{x_high:g}%, {bin_width}% bins)",
        fontsize=13,
        fontweight="bold",
    )
    plt.tight_layout()
    plt.savefig(out_path("ani_identity_three_panels.png"), dpi=300)
    plt.close()
    print(
        "Saved three-panel histogram to"
        f" {out_path('ani_identity_three_panels.png')}"
    )


if __name__ == "__main__": #this kicks off the statistics pipeline!
  analyze_and_pivot_benchmarks()
  
''' in the event the pipeline loads you in at the bottom of this script, if you scroll to the top there will
be a config zone. You can set specific ranges and also the infile and outfiles. The pipeline is meant to 
run the statistics on ANI values from the main ANI benchmarking pipeline. It is specifically made for FastANI, skANI and MASH
'''
