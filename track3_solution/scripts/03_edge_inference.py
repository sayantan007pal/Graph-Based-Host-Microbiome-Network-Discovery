"""
Track 3: Multi-Method Edge Inference System
Purpose: Infer microbe-cytokine interactions using multiple statistical approaches

Innovation: Combines correlation, mutual information, partial correlation,
and body-site-specific analysis to build robust interaction network
"""

import pandas as pd
import numpy as np
from scipy import stats
from scipy.stats import spearmanr
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import mutual_info_regression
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

    def compute_correlation_edges(self, method='spearman', threshold=0.3, pval_threshold=0.05):
        """
        Compute correlation-based edges

        Spearman correlation is preferred for microbiome data due to:
        1. Compositional nature (relative abundances)
        2. Non-normal distributions
        3. Robustness to outliers
        """
        print(f"\n🔗 Computing {method} correlation edges...")

        edges = []
        body_site = self.full_df['BodySite_x'].iloc[0] if 'BodySite_x' in self.full_df.columns else 'All'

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
                    corr, pval = stats.pearsonr(data[microbe], data[cytokine])
                else:
                    continue

                # Filter by threshold and significance
                if abs(corr) >= threshold and pval < pval_threshold:
                    edges.append({
                        'source': microbe,
                        'target': cytokine,
                        'weight': abs(corr),
                        'correlation': corr,
                        'pvalue': pval,
                        'method': method,
                        'n_samples': len(data)
                    })

        edges_df = pd.DataFrame(edges)
        print(f"   ✓ Found {len(edges_df)} significant edges (|corr| >= {threshold}, p < {pval_threshold})")

        return edges_df

    def compute_mutual_information_edges(self, threshold=0.1):
        """
        Compute mutual information-based edges

        MI captures non-linear relationships that correlation might miss
        Particularly useful for host-microbiome interactions which can be complex
        """
        print(f"\n🔗 Computing mutual information edges...")

        edges = []

        for microbe in self.microbiome_features:
            # Compute MI for each cytokine separately
            for cytokine in self.cytokine_features:
                # Get clean paired data (no NaNs)
                data = self.full_df[[microbe, cytokine]].dropna()

                if len(data) < 10:
                    continue

                X = data[microbe].values.reshape(-1, 1)
                y = data[cytokine].values

                mi_score = mutual_info_regression(X, y, random_state=42)[0]

                if mi_score >= threshold:
                    edges.append({
                        'source': microbe,
                        'target': cytokine,
                        'weight': mi_score,
                        'mutual_info': mi_score,
                        'method': 'mutual_information',
                        'n_samples': len(data)
                    })

        edges_df = pd.DataFrame(edges)
        print(f"   ✓ Found {len(edges_df)} edges with MI >= {threshold}")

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

    def compute_health_status_differential_edges(self):
        """
        Identify edges that differ between health states

        Finds interactions enriched in diabetic vs normal individuals
        Captures disease-specific host-microbiome dynamics
        """
        print(f"\n🏥 Computing health-status differential edges...")

        differential_edges = []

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
                    corr_d, pval_d = spearmanr(diabetic_pairs[microbe], diabetic_pairs[cytokine])
                else:
                    corr_d, pval_d = 0, 1

                # Correlation in normal group
                normal_pairs = normal_data[[microbe, cytokine]].dropna()
                if len(normal_pairs) >= 5:
                    corr_n, pval_n = spearmanr(normal_pairs[microbe], normal_pairs[cytokine])
                else:
                    corr_n, pval_n = 0, 1

                # Check if correlation differs significantly
                corr_diff = abs(corr_d - corr_n)

                if corr_diff >= 0.3 and (pval_d < 0.05 or pval_n < 0.05):
                    differential_edges.append({
                        'source': microbe,
                        'target': cytokine,
                        'weight': corr_diff,
                        'corr_diabetic': corr_d,
                        'corr_normal': corr_n,
                        'pval_diabetic': pval_d,
                        'pval_normal': pval_n,
                        'enriched_in': 'diabetic' if abs(corr_d) > abs(corr_n) else 'normal',
                        'method': 'differential'
                    })

        edges_df = pd.DataFrame(differential_edges)
        print(f"   ✓ Found {len(edges_df)} differential edges")

        return edges_df

    def aggregate_edges(self, correlation_edges, mi_edges, bodysite_edges, differential_edges):
        """
        Aggregate edges from multiple methods into unified network

        Strategy: Combine evidence from different methods
        Edges supported by multiple methods get higher confidence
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
    """Run edge inference pipeline"""
    print("=" * 70)
    print("  TRACK 3: MULTI-METHOD EDGE INFERENCE")
    print("=" * 70)

    data_path = Path(__file__).parent.parent / 'data'
    results_path = Path(__file__).parent.parent / 'results/graphs'
    results_path.mkdir(parents=True, exist_ok=True)

    # Initialize engine
    engine = EdgeInferenceEngine(
        data_path / 'integrated_data.csv',
        data_path / 'microbiome_features.csv'
    )

    # Run all edge inference methods
    corr_edges = engine.compute_correlation_edges(method='spearman', threshold=0.3)
    mi_edges = engine.compute_mutual_information_edges(threshold=0.1)
    bodysite_edges = engine.compute_body_site_specific_edges()
    diff_edges = engine.compute_health_status_differential_edges()

    # Aggregate edges
    final_edges = engine.aggregate_edges(corr_edges, mi_edges, bodysite_edges, diff_edges)

    # Save results
    engine.save_edges(final_edges, results_path, 'final_network_edges.csv')
    engine.save_edges(corr_edges, results_path, 'correlation_edges.csv')
    engine.save_edges(mi_edges, results_path, 'mi_edges.csv')
    engine.save_edges(bodysite_edges, results_path, 'bodysite_edges.csv')
    engine.save_edges(diff_edges, results_path, 'differential_edges.csv')

    print("\n✅ Edge inference complete!")
    print(f"   Final network: {len(final_edges)} edges")
    print(f"   High-confidence (>2 methods): {(final_edges['num_methods'] >= 2).sum()} edges")
    print("=" * 70)


if __name__ == "__main__":
    main()
