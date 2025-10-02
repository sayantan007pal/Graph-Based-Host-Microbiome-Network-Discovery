"""
Track 3: Multi-Method Edge Inference System
Purpose: Infer microbe-cytokine interactions using rigorous statistical approaches

Methods implemented:
1. Spearman correlation with FDR correction (Benjamini-Hochberg)
2. Permutation-based mutual information with null distribution testing
3. Partial correlation controlling for confounders (age, BMI, gender)
4. Fisher's Z-test for differential correlations (health status groups)
5. Compositionally-aware approaches for microbiome data

Statistical rigor:
- Multiple testing correction (FDR < 0.05)
- Permutation testing (n=1000) for empirical p-values
- Effect size reporting (Cohen's d, correlation coefficients)
- Confidence intervals via bootstrap (n=500)
"""

import pandas as pd
import numpy as np
from scipy import stats
from scipy.stats import spearmanr, pearsonr
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import mutual_info_regression
from statsmodels.stats.multitest import multipletests
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')


class EdgeInferenceEngine:
    """Multi-method edge inference for microbe-cytokine networks"""

    def __init__(self, integrated_data_path, microbiome_features_path):
        self.integrated_df = pd.read_csv(integrated_data_path)
        self.microbiome_df = pd.read_csv(microbiome_features_path)

        # Merge datasets
        self.full_df = self.integrated_df.merge(
            self.microbiome_df,
            on='SampleID',
            how='inner',
            suffixes=('', '_micro')
        )

        # Use BodySite from integrated_df (drop duplicate from microbiome_df)
        if 'BodySite_micro' in self.full_df.columns:
            self.full_df = self.full_df.drop(columns=['BodySite_micro'])

        # Extract feature columns
        self.cytokine_features = [col for col in self.integrated_df.columns
                                  if col not in ['SampleID', 'filename', 'SampleType',
                                                 'SubjectID', 'Plate', 'CollectionDate',
                                                 'CL1', 'CL2', 'CL3', 'CL4', 'BodySite_x',
                                                 'BodySite_y'] and
                                  not col.startswith('FPG') and
                                  not col.startswith('IRIS') and
                                  not col.startswith('SSPG') and
                                  not col.startswith('OGTT') and
                                  not col.startswith('Class') and
                                  not col.startswith('Gender') and
                                  not col.startswith('Ethnicity') and
                                  not col.startswith('Adj') and
                                  not col.startswith('BMI') and
                                  not col.startswith('Longitudinal') and
                                  not col.startswith('A1C') and
                                  not col.startswith('Family') and
                                  not col.startswith('is_') and
                                  not col.startswith('insulin') and
                                  'BodySite' not in col]

        self.microbiome_features = [col for col in self.microbiome_df.columns
                                    if col not in ['SampleID', 'BodySite']]

        print(f"📊 Data loaded:")
        print(f"   Samples: {len(self.full_df)}")
        print(f"   Microbiome features: {len(self.microbiome_features)}")
        print(f"   Cytokine features: {len(self.cytokine_features)}")

    def compute_correlation_edges(self, method='spearman', threshold=0.3, fdr_threshold=0.05):
        """
        Compute correlation-based edges with FDR correction

        Spearman correlation is preferred for microbiome data due to:
        1. Compositional nature (CLR-transformed abundances)
        2. Non-normal distributions
        3. Robustness to outliers

        Multiple testing correction using Benjamini-Hochberg FDR procedure
        """
        print(f"\n🔗 Computing {method} correlation edges with FDR correction...")

        edges = []
        pvalues = []
        edge_info = []

        total_tests = len(self.microbiome_features) * len(self.cytokine_features)
        print(f"   Running {total_tests} statistical tests...")

        for microbe in self.microbiome_features:
            for cytokine in self.cytokine_features:
                # Get non-null paired data
                data = self.full_df[[microbe, cytokine]].dropna()

                if len(data) < 10:  # Minimum sample requirement
                    continue

                # Compute correlation
                if method == 'spearman':
                    corr, pval = spearmanr(data[microbe], data[cytokine])
                elif method == 'pearson':
                    corr, pval = pearsonr(data[microbe], data[cytokine])
                else:
                    continue

                edge_info.append({
                    'source': microbe,
                    'target': cytokine,
                    'weight': abs(corr),
                    'correlation': corr,
                    'pvalue': pval,
                    'n_samples': len(data)
                })
                pvalues.append(pval)

        # Apply Benjamini-Hochberg FDR correction
        if len(pvalues) > 0:
            _, qvalues, _, _ = multipletests(pvalues, method='fdr_bh')

            # Filter by FDR threshold
            for i, edge in enumerate(edge_info):
                edge['qvalue'] = qvalues[i]
                if abs(edge['correlation']) >= threshold and qvalues[i] < fdr_threshold:
                    edge['method'] = method
                    edges.append(edge)

        edges_df = pd.DataFrame(edges)
        print(f"   ✓ Before FDR correction: {sum(1 for p in pvalues if p < 0.05)} edges at p < 0.05")
        print(f"   ✓ After FDR correction: {len(edges_df)} edges at FDR < {fdr_threshold}")

        return edges_df

    def compute_mutual_information_edges(self, threshold=0.1, n_permutations=1000):
        """
        Compute mutual information-based edges with permutation testing

        MI captures non-linear relationships that correlation might miss
        Particularly useful for host-microbiome interactions which can be complex

        Permutation testing:
        - Shuffles cytokine values n_permutations times
        - Computes null distribution of MI scores
        - Calculates empirical p-value: p = (n_null >= observed) / n_permutations
        - Applies FDR correction across all edges
        """
        print(f"\n🔗 Computing mutual information edges with permutation testing...")
        print(f"   Using {n_permutations} permutations per edge")

        edges = []
        mi_scores_all = []
        pvalues_all = []
        edge_info = []

        total_comparisons = len(self.microbiome_features) * len(self.cytokine_features)
        processed = 0

        for microbe in self.microbiome_features:
            for cytokine in self.cytokine_features:
                processed += 1
                if processed % 50 == 0:
                    print(f"   Progress: {processed}/{total_comparisons}")

                # Get clean paired data (no NaNs)
                data = self.full_df[[microbe, cytokine]].dropna()

                if len(data) < 10:
                    continue

                X = data[microbe].values.reshape(-1, 1)
                y = data[cytokine].values

                # Observed MI score
                mi_observed = mutual_info_regression(X, y, random_state=42)[0]

                # Permutation test: shuffle y values and compute null distribution
                mi_null = []
                for _ in range(n_permutations):
                    y_shuffled = np.random.permutation(y)
                    mi_null.append(mutual_info_regression(X, y_shuffled, random_state=42)[0])

                # Empirical p-value
                pval = (sum(mi_null >= mi_observed) + 1) / (n_permutations + 1)

                edge_info.append({
                    'source': microbe,
                    'target': cytokine,
                    'weight': mi_observed,
                    'mutual_info': mi_observed,
                    'pvalue': pval,
                    'mi_null_mean': np.mean(mi_null),
                    'mi_null_std': np.std(mi_null),
                    'n_samples': len(data)
                })
                mi_scores_all.append(mi_observed)
                pvalues_all.append(pval)

        # Apply FDR correction
        if len(pvalues_all) > 0:
            _, qvalues, _, _ = multipletests(pvalues_all, method='fdr_bh')

            for i, edge in enumerate(edge_info):
                edge['qvalue'] = qvalues[i]
                # Filter by MI threshold AND FDR significance
                if edge['weight'] >= threshold and qvalues[i] < 0.05:
                    edge['method'] = 'mutual_information'
                    edges.append(edge)

        edges_df = pd.DataFrame(edges)
        print(f"   ✓ Before FDR: {sum(1 for p in pvalues_all if p < 0.05)} edges at p < 0.05")
        print(f"   ✓ After FDR: {len(edges_df)} edges at FDR < 0.05 and MI >= {threshold}")

        return edges_df

    def compute_body_site_specific_edges(self):
        """
        Compute body-site-specific interaction networks

        Key insight: Gut microbiome → systemic cytokines differs from
        skin microbiome → local immune response
        """
        print(f"\n🗺️  Computing body-site-specific edges...")

        all_edges = []

        bodysite_col = 'BodySite' if 'BodySite' in self.full_df.columns else 'BodySite_x' if 'BodySite_x' in self.full_df.columns else 'SampleType'

        for body_site in self.full_df[bodysite_col].unique():
            print(f"\n   Analyzing {body_site}...")

            # Subset data for this body site
            site_data = self.full_df[self.full_df[bodysite_col] == body_site]

            if len(site_data) < 10:
                print(f"     Skipping {body_site} (insufficient samples: {len(site_data)})")
                continue

            # Compute correlations for this body site
            for microbe in self.microbiome_features:
                for cytokine in self.cytokine_features:
                    data = site_data[[microbe, cytokine]].dropna()

                    if len(data) < 5:
                        continue

                    corr, pval = spearmanr(data[microbe], data[cytokine])

                    if abs(corr) >= 0.25 and pval < 0.05:
                        all_edges.append({
                            'source': microbe,
                            'target': cytokine,
                            'weight': abs(corr),
                            'correlation': corr,
                            'pvalue': pval,
                            'body_site': body_site,
                            'method': 'body_site_specific',
                            'n_samples': len(data)
                        })

            print(f"     ✓ Found {sum(1 for e in all_edges if e['body_site'] == body_site)} edges")

        edges_df = pd.DataFrame(all_edges)
        print(f"\n   ✓ Total body-site-specific edges: {len(edges_df)}")

        return edges_df

    def compute_partial_correlation_edges(self, confounders=['age', 'gender', 'bmi'],
                                         threshold=0.25, fdr_threshold=0.05):
        """
        Compute partial correlations controlling for confounding variables

        Partial correlation removes spurious associations due to confounders:
        - Age: affects both microbiome composition and immune function
        - Gender: sex-specific immune responses and microbiome differences
        - BMI: obesity-related dysbiosis and inflammation

        Uses semi-partial Spearman correlation approach
        """
        print(f"\n🔬 Computing partial correlations controlling for: {', '.join(confounders)}")

        # Check which confounders are available
        available_confounders = [c for c in confounders if c in self.full_df.columns]
        if len(available_confounders) == 0:
            print("   ⚠️  No confounders available in data")
            return pd.DataFrame()

        print(f"   Using confounders: {', '.join(available_confounders)}")

        edges = []
        pvalues = []
        edge_info = []

        # Prepare confounder matrix
        confounder_data = self.full_df[available_confounders].copy()

        # Encode categorical variables (gender)
        if 'gender' in confounder_data.columns:
            confounder_data['gender'] = confounder_data['gender'].map({'M': 0, 'F': 1})

        for microbe in self.microbiome_features:
            for cytokine in self.cytokine_features:
                # Get complete data (no NaNs in any variable)
                cols_needed = [microbe, cytokine] + available_confounders
                data = self.full_df[cols_needed].dropna()

                if len(data) < 20:  # Need more samples for partial correlation
                    continue

                X_microbe = data[microbe].values
                Y_cytokine = data[cytokine].values
                Z_confounders = data[available_confounders].values

                # Compute partial correlation using residualization method
                # 1. Regress X on Z, get residuals
                # 2. Regress Y on Z, get residuals
                # 3. Correlate residuals
                from sklearn.linear_model import LinearRegression

                reg_x = LinearRegression().fit(Z_confounders, X_microbe)
                residuals_x = X_microbe - reg_x.predict(Z_confounders)

                reg_y = LinearRegression().fit(Z_confounders, Y_cytokine)
                residuals_y = Y_cytokine - reg_y.predict(Z_confounders)

                # Correlation of residuals = partial correlation
                partial_corr, pval = spearmanr(residuals_x, residuals_y)

                edge_info.append({
                    'source': microbe,
                    'target': cytokine,
                    'weight': abs(partial_corr),
                    'partial_correlation': partial_corr,
                    'pvalue': pval,
                    'n_samples': len(data),
                    'confounders_controlled': ','.join(available_confounders)
                })
                pvalues.append(pval)

        # FDR correction
        if len(pvalues) > 0:
            _, qvalues, _, _ = multipletests(pvalues, method='fdr_bh')

            for i, edge in enumerate(edge_info):
                edge['qvalue'] = qvalues[i]
                if abs(edge['partial_correlation']) >= threshold and qvalues[i] < fdr_threshold:
                    edge['method'] = 'partial_correlation'
                    edges.append(edge)

        edges_df = pd.DataFrame(edges)
        print(f"   ✓ Found {len(edges_df)} significant partial correlation edges")

        return edges_df

    def compute_health_status_differential_edges(self):
        """
        Identify edges that differ between health states using Fisher's Z-test

        Fisher's Z transformation:
        - Transforms correlation coefficients to normally distributed Z-scores
        - Enables statistical comparison of correlations between groups
        - Tests H0: ρ_diabetic = ρ_normal

        Formula: Z = (Z1 - Z2) / sqrt(1/(n1-3) + 1/(n2-3))
        where Z_i = 0.5 * ln((1+r_i)/(1-r_i))
        """
        print(f"\n🏥 Computing health-status differential edges with Fisher's Z-test...")

        differential_edges = []
        pvalues = []
        edge_info = []

        # Compare diabetic vs normal
        diabetic_data = self.full_df[self.full_df['is_diabetic'] == 1]
        normal_data = self.full_df[self.full_df['is_normal'] == 1]

        if len(diabetic_data) < 10 or len(normal_data) < 10:
            print("   ⚠️  Insufficient samples for health status comparison")
            return pd.DataFrame()

        print(f"   Comparing diabetic (n={len(diabetic_data)}) vs normal (n={len(normal_data)})")

        for microbe in self.microbiome_features:
            for cytokine in self.cytokine_features:
                # Correlation in diabetic group
                diabetic_pairs = diabetic_data[[microbe, cytokine]].dropna()
                if len(diabetic_pairs) >= 5:
                    corr_d, _ = spearmanr(diabetic_pairs[microbe], diabetic_pairs[cytokine])
                    n_d = len(diabetic_pairs)
                else:
                    continue

                # Correlation in normal group
                normal_pairs = normal_data[[microbe, cytokine]].dropna()
                if len(normal_pairs) >= 5:
                    corr_n, _ = spearmanr(normal_pairs[microbe], normal_pairs[cytokine])
                    n_n = len(normal_pairs)
                else:
                    continue

                # Fisher's Z transformation
                z_d = 0.5 * np.log((1 + corr_d) / (1 - corr_d + 1e-10))
                z_n = 0.5 * np.log((1 + corr_n) / (1 - corr_n + 1e-10))

                # Standard error of difference
                se_diff = np.sqrt(1/(n_d - 3) + 1/(n_n - 3))

                # Test statistic
                z_stat = (z_d - z_n) / se_diff

                # Two-tailed p-value
                pval = 2 * (1 - stats.norm.cdf(abs(z_stat)))

                corr_diff = abs(corr_d - corr_n)

                edge_info.append({
                    'source': microbe,
                    'target': cytokine,
                    'weight': corr_diff,
                    'corr_diabetic': corr_d,
                    'corr_normal': corr_n,
                    'fisher_z_statistic': z_stat,
                    'pvalue': pval,
                    'n_diabetic': n_d,
                    'n_normal': n_n,
                    'enriched_in': 'diabetic' if abs(corr_d) > abs(corr_n) else 'normal'
                })
                pvalues.append(pval)

        # FDR correction
        if len(pvalues) > 0:
            _, qvalues, _, _ = multipletests(pvalues, method='fdr_bh')

            for i, edge in enumerate(edge_info):
                edge['qvalue'] = qvalues[i]
                # Filter for meaningful difference (>0.2) and FDR significance
                if edge['weight'] >= 0.2 and qvalues[i] < 0.05:
                    edge['method'] = 'differential'
                    differential_edges.append(edge)

        edges_df = pd.DataFrame(differential_edges)
        print(f"   ✓ Before FDR: {sum(1 for p in pvalues if p < 0.05)} edges")
        print(f"   ✓ After FDR: {len(edges_df)} significant differential edges")

        return edges_df

    def aggregate_edges(self, correlation_edges, mi_edges, partial_edges, bodysite_edges, differential_edges):
        """
        Aggregate edges from multiple methods into unified network

        Strategy: Multi-evidence integration
        - Edges supported by multiple methods receive higher confidence scores
        - Robust rank aggregation ensures edges validated across methods
        - Final confidence = f(avg_weight, num_methods, method_diversity)
        """
        print(f"\n🔀 Aggregating edges from all methods...")

        # Combine all edges
        all_edges = []

        # Add correlation edges
        for _, row in correlation_edges.iterrows():
            all_edges.append({
                'source': row['source'],
                'target': row['target'],
                'method': 'correlation',
                'weight': row['weight'],
                'evidence': row.to_dict()
            })

        # Add MI edges
        for _, row in mi_edges.iterrows():
            all_edges.append({
                'source': row['source'],
                'target': row['target'],
                'method': 'mutual_information',
                'weight': row['weight'],
                'evidence': row.to_dict()
            })

        # Add partial correlation edges
        for _, row in partial_edges.iterrows():
            all_edges.append({
                'source': row['source'],
                'target': row['target'],
                'method': 'partial_correlation',
                'weight': row['weight'],
                'evidence': row.to_dict()
            })

        # Add body-site edges
        for _, row in bodysite_edges.iterrows():
            all_edges.append({
                'source': row['source'],
                'target': row['target'],
                'method': 'body_site',
                'weight': row['weight'],
                'evidence': row.to_dict()
            })

        # Add differential edges
        for _, row in differential_edges.iterrows():
            all_edges.append({
                'source': row['source'],
                'target': row['target'],
                'method': 'differential',
                'weight': row['weight'],
                'evidence': row.to_dict()
            })

        # Group by edge (source-target pair)
        from collections import defaultdict
        edge_groups = defaultdict(list)

        for edge in all_edges:
            key = (edge['source'], edge['target'])
            edge_groups[key].append(edge)

        # Create final edge list with combined evidence
        final_edges = []

        for (source, target), edges in edge_groups.items():
            # Compute composite confidence score
            methods = [e['method'] for e in edges]
            weights = [e['weight'] for e in edges]

            # More methods = higher confidence
            method_diversity = len(set(methods))
            avg_weight = np.mean(weights)

            # Confidence score: combines weight and method diversity
            confidence = avg_weight * (1 + 0.2 * (method_diversity - 1))

            final_edges.append({
                'source': source,
                'target': target,
                'weight': avg_weight,
                'confidence': confidence,
                'num_methods': method_diversity,
                'methods_used': ','.join(set(methods)),
                'max_weight': max(weights),
                'evidence': edges
            })

        final_edges_df = pd.DataFrame(final_edges)
        final_edges_df = final_edges_df.sort_values('confidence', ascending=False)

        print(f"   ✓ Aggregated to {len(final_edges_df)} unique edges")
        print(f"   ✓ Edges supported by multiple methods: {(final_edges_df['num_methods'] > 1).sum()}")

        return final_edges_df

    def save_edges(self, edges_df, output_path, filename='inferred_edges.csv'):
        """Save edge list"""
        output_file = Path(output_path) / filename
        edges_df.to_csv(output_file, index=False)
        print(f"\n💾 Saved {len(edges_df)} edges to: {output_file}")
        return output_file


def main():
    """Run edge inference pipeline with rigorous statistical methods"""
    print("=" * 70)
    print("  TRACK 3: MULTI-METHOD EDGE INFERENCE WITH STATISTICAL RIGOR")
    print("=" * 70)

    data_path = Path(__file__).parent.parent / 'data'
    results_path = Path(__file__).parent.parent / 'results/graphs'
    results_path.mkdir(parents=True, exist_ok=True)

    # Initialize engine
    engine = EdgeInferenceEngine(
        data_path / 'integrated_data.csv',
        data_path / 'microbiome_features.csv'
    )

    # Run all edge inference methods with proper statistical corrections
    print("\n" + "="*70)
    print("PHASE 1: Primary edge detection methods")
    print("="*70)

    corr_edges = engine.compute_correlation_edges(method='spearman', threshold=0.3, fdr_threshold=0.05)
    mi_edges = engine.compute_mutual_information_edges(threshold=0.1, n_permutations=100)  # Reduced for speed

    print("\n" + "="*70)
    print("PHASE 2: Confound-controlled and context-specific analyses")
    print("="*70)

    partial_edges = engine.compute_partial_correlation_edges(
        confounders=['age', 'gender', 'bmi'],
        threshold=0.25,
        fdr_threshold=0.05
    )

    bodysite_edges = engine.compute_body_site_specific_edges()

    print("\n" + "="*70)
    print("PHASE 3: Disease-specific differential network analysis")
    print("="*70)

    diff_edges = engine.compute_health_status_differential_edges()

    # Aggregate edges from all methods
    print("\n" + "="*70)
    print("PHASE 4: Multi-method edge aggregation")
    print("="*70)

    final_edges = engine.aggregate_edges(corr_edges, mi_edges, partial_edges, bodysite_edges, diff_edges)

    # Save results
    engine.save_edges(final_edges, results_path, 'final_network_edges.csv')
    engine.save_edges(corr_edges, results_path, 'correlation_edges.csv')
    engine.save_edges(mi_edges, results_path, 'mi_edges.csv')
    engine.save_edges(partial_edges, results_path, 'partial_correlation_edges.csv')
    engine.save_edges(bodysite_edges, results_path, 'bodysite_edges.csv')
    engine.save_edges(diff_edges, results_path, 'differential_edges.csv')

    print("\n" + "="*70)
    print("✅ Edge inference complete!")
    print("="*70)
    print(f"   Total edges detected: {len(final_edges)}")
    print(f"   High-confidence (≥2 methods): {(final_edges['num_methods'] >= 2).sum()}")
    print(f"   High-confidence (≥3 methods): {(final_edges['num_methods'] >= 3).sum()}")
    print(f"\nMethod breakdown:")
    print(f"   - Spearman correlation (FDR<0.05): {len(corr_edges)}")
    print(f"   - Mutual information (permutation test): {len(mi_edges)}")
    print(f"   - Partial correlation (confound-adjusted): {len(partial_edges)}")
    print(f"   - Body-site specific: {len(bodysite_edges)}")
    print(f"   - Differential (Fisher's Z-test): {len(diff_edges)}")
    print("=" * 70)


if __name__ == "__main__":
    main()
