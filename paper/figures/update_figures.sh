#!/bin/zsh
# Copy the paper's figures from the study folders that make them (run from anywhere).
# Re-run after a study is rerun; the paper only ever reads figures/.
HERE=${0:A:h}
REPO=${HERE:h:h}
cd $HERE
cp $REPO/simulation_study/admix_thru_b_plus_ancient/summary/figures/topology_candidates.png recent_ancient_topologies.png
cp $REPO/simulation_study/admix_thru_b_plus_ancient/summary/figures/win_rate_true.png       recent_ancient_win_rate.png
cp $REPO/simulation_study/admix_thru_b_plus_ancient/summary/figures/win_rate_hapibd.png     recent_ancient_win_rate_hapibd.png
cp $REPO/simulation_study/four_leaf_b_admixture_growth_ne/summary/figures/elbo_vs_logz.png  elbo_vs_logz.png
cp $REPO/topology_selection/runs/default/graphs.png                                          search_graphs.png
cp $REPO/topology_selection/runs/default/landscape.png                                       search_landscape.png
cp $REPO/topology_selection/runs/default/close_graphs/margins.png                            search_margins.png
cp $REPO/simulation_study/admix_thru_b_plus_ancient/summary/figures/parameters_true.png   parameters_recent_ancient.png
cp $REPO/simulation_study/four_leaf_b_admixture_growth_ne/summary/figures/parameters_true.png parameters_growth.png
cp $REPO/simulation_study/four_leaf_b_admixture_varying_ne/summary/figures/parameters_true.png parameters_varying.png
cp $REPO/real_data/runs/default/best_graphs.png                                             real_best_graphs.png
cp $REPO/real_data/runs/default/greedy_graphs_from_tree.png real_graphs_from_tree.png
cp $REPO/real_data/runs/default/greedy_graphs_from_best.png real_graphs_from_best.png
cp $REPO/real_data/runs/default/similarity/pca.png real_reference_pca.png
echo "updated: $(ls *.png | tr '\n' ' ')"
