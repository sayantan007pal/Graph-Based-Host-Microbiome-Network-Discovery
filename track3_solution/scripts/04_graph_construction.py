"""
Track 3: Graph Construction & Visualization
Purpose: Build heterogeneous graph and create network visualizations
"""

import pandas as pd
import numpy as np
import networkx as nx
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import json
import warnings
warnings.filterwarnings('ignore')

class GraphBuilder:
    """Build and visualize microbe-cytokine interaction network"""

    def __init__(self, edges_path, microbiome_features_path, cytokine_features_path):
        self.edges_df = pd.read_csv(edges_path)
        with open(microbiome_features_path, 'r') as f:
            self.microbiome_features = [line.strip() for line in f]
        with open(cytokine_features_path, 'r') as f:
            self.cytokine_features = [line.strip() for line in f]

        self.G = None

    def build_heterogeneous_graph(self):
        """
        Build heterogeneous graph with microbe and cytokine nodes

        Node types:
        - Microbes (type=microbe)
        - Cytokines (type=cytokine)

        Edges: Inferred microbe-cytokine interactions
        """
        print("🔨 Building heterogeneous graph...")

        self.G = nx.Graph()

        # Add microbe nodes
        for microbe in self.microbiome_features:
            self.G.add_node(microbe, node_type='microbe', bipartite=0)

        # Add cytokine nodes
        for cytokine in self.cytokine_features:
            self.G.add_node(cytokine, node_type='cytokine', bipartite=1)

        # Add edges
        for _, row in self.edges_df.iterrows():
            self.G.add_edge(
                row['source'],
                row['target'],
                weight=row['weight'],
                confidence=row['confidence'],
                methods=row['methods_used']
            )

        print(f"   ✓ Graph built:")
        print(f"     - Nodes: {self.G.number_of_nodes()} ({len(self.microbiome_features)} microbes + {len(self.cytokine_features)} cytokines)")
        print(f"     - Edges: {self.G.number_of_edges()}")
        print(f"     - Density: {nx.density(self.G):.4f}")

        return self.G

    def create_adjacency_matrix(self, output_path):
        """Create adjacency matrix representation"""
        print("\n📊 Creating adjacency matrix...")

        # Get bipartite sets
        microbes = [n for n, d in self.G.nodes(data=True) if d['node_type'] == 'microbe']
        cytokines = [n for n, d in self.G.nodes(data=True) if d['node_type'] == 'cytokine']

        # Create adjacency matrix (microbes × cytokines)
        adj_matrix = np.zeros((len(microbes), len(cytokines)))

        for i, microbe in enumerate(microbes):
            for j, cytokine in enumerate(cytokines):
                if self.G.has_edge(microbe, cytokine):
                    adj_matrix[i, j] = self.G[microbe][cytokine]['weight']

        # Save as CSV
        adj_df = pd.DataFrame(adj_matrix, index=microbes, columns=cytokines)
        adj_file = Path(output_path) / 'adjacency_matrix.csv'
        adj_df.to_csv(adj_file)
        print(f"   ✓ Saved adjacency matrix ({len(microbes)} × {len(cytokines)}) to: {adj_file}")

        return adj_df

    def export_edge_list(self, output_path):
        """Export edge list in submission format"""
        print("\n📝 Exporting edge list...")

        edge_list = []
        for u, v, data in self.G.edges(data=True):
            edge_list.append({
                'source_node': u,
                'target_node': v,
                'weight': data['weight'],
                'confidence': data.get('confidence', data['weight']),
                'methods': data.get('methods', 'unknown')
            })

        edge_df = pd.DataFrame(edge_list)
        edge_file = Path(output_path) / 'submission_edge_list.csv'
        edge_df.to_csv(edge_file, index=False)
        print(f"   ✓ Saved edge list ({len(edge_list)} edges) to: {edge_file}")

        return edge_df

    def export_graphml(self, output_path):
        """Export graph in GraphML format for Cytoscape"""
        graphml_file = Path(output_path) / 'network.graphml'
        nx.write_graphml(self.G, graphml_file)
        print(f"   ✓ Saved GraphML to: {graphml_file}")

    def compute_network_statistics(self):
        """Compute network centrality measures"""
        print("\n📈 Computing network statistics...")

        stats = {}

        # Degree centrality
        degree_cent = nx.degree_centrality(self.G)
        stats['degree_centrality'] = degree_cent

        # Betweenness centrality
        betweenness_cent = nx.betweenness_centrality(self.G, weight='weight')
        stats['betweenness_centrality'] = betweenness_cent

        # Top hubs
        top_microbes = sorted([(n, d) for n, d in degree_cent.items()
                               if self.G.nodes[n]['node_type'] == 'microbe'],
                              key=lambda x: x[1], reverse=True)[:5]

        top_cytokines = sorted([(n, d) for n, d in degree_cent.items()
                                if self.G.nodes[n]['node_type'] == 'cytokine'],
                               key=lambda x: x[1], reverse=True)[:5]

        print(f"\n   🔝 Top Hub Microbes (by degree):")
        for node, cent in top_microbes:
            degree = self.G.degree(node)
            print(f"      {node:30s} - degree: {degree:3d}, centrality: {cent:.3f}")

        print(f"\n   🔝 Top Hub Cytokines (by degree):")
        for node, cent in top_cytokines:
            degree = self.G.degree(node)
            print(f"      {node:30s} - degree: {degree:3d}, centrality: {cent:.3f}")

        return stats

    def visualize_network(self, output_path, max_nodes=100):
        """Create network visualization"""
        print(f"\n🎨 Creating network visualization...")

        # For large networks, show only high-confidence edges
        if self.G.number_of_edges() > 100:
            # Get top edges by confidence
            edges_data = [(u, v, d['confidence']) for u, v, d in self.G.edges(data=True)]
            edges_data.sort(key=lambda x: x[2], reverse=True)
            top_edges = edges_data[:100]

            # Create subgraph with top edges
            G_viz = nx.Graph()
            for u, v, conf in top_edges:
                G_viz.add_edge(u, v, weight=self.G[u][v]['weight'], confidence=conf)
                G_viz.nodes[u].update(self.G.nodes[u])
                G_viz.nodes[v].update(self.G.nodes[v])
        else:
            G_viz = self.G

        # Create figure
        fig, ax = plt.subplots(figsize=(16, 12))

        # Layout: bipartite
        microbes = [n for n, d in G_viz.nodes(data=True) if d.get('node_type') == 'microbe']
        cytokines = [n for n, d in G_viz.nodes(data=True) if d.get('node_type') == 'cytokine']

        # Position nodes
        pos = {}
        for i, microbe in enumerate(microbes):
            pos[microbe] = (0, i * (len(cytokines) / max(len(microbes), 1)))
        for i, cytokine in enumerate(cytokines):
            pos[cytokine] = (1, i)

        # Draw edges
        edges = G_viz.edges()
        weights = [G_viz[u][v].get('weight', 0.5) for u, v in edges]

        nx.draw_networkx_edges(G_viz, pos, width=[w*2 for w in weights],
                               alpha=0.5, edge_color='gray', ax=ax)

        # Draw nodes
        nx.draw_networkx_nodes(G_viz, pos, nodelist=microbes,
                              node_color='#FF6B6B', node_size=300,
                              label='Microbes', ax=ax)
        nx.draw_networkx_nodes(G_viz, pos, nodelist=cytokines,
                              node_color='#4ECDC4', node_size=300,
                              label='Cytokines', ax=ax)

        # Draw labels
        labels = {n: n.replace('microbe_', '').replace('kmer_', '')[:15] for n in G_viz.nodes()}
        nx.draw_networkx_labels(G_viz, pos, labels, font_size=8, ax=ax)

        ax.set_title('Microbe-Cytokine Interaction Network\n(Top 100 Edges by Confidence)',
                    fontsize=16, fontweight='bold')
        ax.legend(loc='upper right', fontsize=12)
        ax.axis('off')

        plt.tight_layout()
        fig_file = Path(output_path) / 'network_visualization.png'
        plt.savefig(fig_file, dpi=300, bbox_inches='tight')
        print(f"   ✓ Saved network visualization to: {fig_file}")
        plt.close()

    def create_heatmap(self, adj_matrix, output_path):
        """Create heatmap of adjacency matrix"""
        print(f"\n🔥 Creating adjacency matrix heatmap...")

        fig, ax = plt.subplots(figsize=(14, 10))

        sns.heatmap(adj_matrix.T, cmap='YlOrRd', cbar_kws={'label': 'Edge Weight'},
                   xticklabels=[x.replace('microbe_', '')[:10] for x in adj_matrix.index],
                   yticklabels=[y[:15] for y in adj_matrix.columns],
                   ax=ax)

        ax.set_xlabel('Microbes', fontsize=12, fontweight='bold')
        ax.set_ylabel('Cytokines', fontsize=12, fontweight='bold')
        ax.set_title('Microbe-Cytokine Interaction Heatmap', fontsize=14, fontweight='bold')

        plt.tight_layout()
        heatmap_file = Path(output_path) / 'interaction_heatmap.png'
        plt.savefig(heatmap_file, dpi=300, bbox_inches='tight')
        print(f"   ✓ Saved heatmap to: {heatmap_file}")
        plt.close()

    def create_degree_distribution(self, output_path):
        """Plot degree distribution"""
        print(f"\n📊 Creating degree distribution plot...")

        degrees = [self.G.degree(n) for n in self.G.nodes()]

        fig, axes = plt.subplots(1, 2, figsize=(14, 5))

        # Histogram
        axes[0].hist(degrees, bins=30, color='steelblue', edgecolor='black', alpha=0.7)
        axes[0].set_xlabel('Degree', fontsize=12)
        axes[0].set_ylabel('Frequency', fontsize=12)
        axes[0].set_title('Degree Distribution', fontsize=14, fontweight='bold')
        axes[0].grid(alpha=0.3)

        # Log-log plot
        degree_counts = pd.Series(degrees).value_counts().sort_index()
        axes[1].loglog(degree_counts.index, degree_counts.values, 'o', color='darkred', markersize=8)
        axes[1].set_xlabel('Degree (log scale)', fontsize=12)
        axes[1].set_ylabel('Frequency (log scale)', fontsize=12)
        axes[1].set_title('Degree Distribution (Log-Log)', fontsize=14, fontweight='bold')
        axes[1].grid(alpha=0.3)

        plt.tight_layout()
        dist_file = Path(output_path) / 'degree_distribution.png'
        plt.savefig(dist_file, dpi=300, bbox_inches='tight')
        print(f"   ✓ Saved degree distribution to: {dist_file}")
        plt.close()


def main():
    """Run graph construction and visualization"""
    print("=" * 70)
    print("  TRACK 3: GRAPH CONSTRUCTION & VISUALIZATION")
    print("=" * 70)

    data_path = Path(__file__).parent.parent / 'data'
    results_path = Path(__file__).parent.parent / 'results/graphs'
    figures_path = Path(__file__).parent.parent / 'results/figures'
    figures_path.mkdir(parents=True, exist_ok=True)

    # Initialize graph builder
    builder = GraphBuilder(
        results_path / 'final_network_edges.csv',
        data_path / 'microbiome_feature_names.txt',
        data_path / 'cytokine_features.txt'
    )

    # Build graph
    G = builder.build_heterogeneous_graph()

    # Create adjacency matrix
    adj_matrix = builder.create_adjacency_matrix(results_path)

    # Export formats
    builder.export_edge_list(results_path)
    builder.export_graphml(results_path)

    # Network statistics
    stats = builder.compute_network_statistics()

    # Visualizations
    builder.visualize_network(figures_path)
    builder.create_heatmap(adj_matrix, figures_path)
    builder.create_degree_distribution(figures_path)

    print("\n✅ Graph construction complete!")
    print("=" * 70)


if __name__ == "__main__":
    main()
