"""
Track 3: Data Integration Pipeline
Author: Award-winning submission
Purpose: Merge microbiome, cytokine, and clinical metadata for graph construction
"""

import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

class DataIntegrator:
    """
    Integrates multi-modal microbiome-immunology data across body sites.

    This class handles the complex task of matching:
    - Microbiome samples (.mgb files) across 4 body sites
    - Cytokine profiles (67 immune markers)
    - Clinical metadata (diabetes status, insulin resistance)
    - Subject-level aggregation for multi-site analysis
    """

    def __init__(self, raw_data_path):
        self.raw_data_path = Path(raw_data_path)
        self.train_df = None
        self.subjects_df = None
        self.cytokine_df = None
        self.integrated_df = None

    def load_data(self):
        """Load all raw data files"""
        print("Loading raw datasets...")

        # Load training manifest (maps .mgb files to samples)
        self.train_df = pd.read_csv(self.raw_data_path / 'Train.csv')
        print(f"  ✓ Loaded {len(self.train_df)} microbiome samples")

        # Load subject clinical metadata
        self.subjects_df = pd.read_csv(self.raw_data_path / 'Train_Subjects.csv')
        print(f"  ✓ Loaded {len(self.subjects_df)} subjects with clinical data")

        # Load cytokine profiles
        self.cytokine_df = pd.read_csv(self.raw_data_path / 'cytokine_profiles.csv')
        print(f"  ✓ Loaded {len(self.cytokine_df)} cytokine measurements")

        # Data quality checks
        self._validate_data()

    def _validate_data(self):
        """Validate data integrity and report overlap"""
        # Check for sample overlap
        train_samples = set(self.train_df['SampleID'])
        cytokine_samples = set(self.cytokine_df['SampleID'])
        overlap = train_samples & cytokine_samples

        print(f"\n📊 Data Overlap Analysis:")
        print(f"  • Microbiome samples: {len(train_samples)}")
        print(f"  • Cytokine samples: {len(cytokine_samples)}")
        print(f"  • Matched samples: {len(overlap)} ({len(overlap)/len(train_samples)*100:.1f}%)")

        # Body site distribution
        print(f"\n🗺️  Body Site Distribution:")
        for site, count in self.train_df['SampleType'].value_counts().items():
            matched = len(self.train_df[
                (self.train_df['SampleType'] == site) &
                (self.train_df['SampleID'].isin(cytokine_samples))
            ])
            print(f"  • {site:10s}: {count:4d} total, {matched:4d} with cytokines")

        # Subject coverage
        subjects_with_data = self.train_df[
            self.train_df['SampleID'].isin(cytokine_samples)
        ]['SubjectID'].nunique()
        print(f"\n👤 Subject Coverage:")
        print(f"  • Total subjects: {len(self.subjects_df)}")
        print(f"  • Subjects with matched data: {subjects_with_data}")

    def integrate_datasets(self):
        """Create unified dataset with microbiome + cytokine + clinical data"""
        print("\n🔗 Integrating datasets...")

        # Step 1: Merge train manifest with cytokine data
        integrated = self.train_df.merge(
            self.cytokine_df,
            on='SampleID',
            how='inner'  # Only keep samples with both microbiome and cytokines
        )
        print(f"  ✓ Step 1: Merged microbiome-cytokine data → {len(integrated)} samples")

        # Step 2: Add subject-level clinical metadata
        integrated = integrated.merge(
            self.subjects_df,
            on='SubjectID',
            how='left'
        )
        print(f"  ✓ Step 2: Added clinical metadata")

        # Step 3: Clean and standardize
        integrated = self._clean_data(integrated)

        self.integrated_df = integrated
        return integrated

    def _clean_data(self, df):
        """Clean and standardize the integrated dataset"""
        # Standardize body site names
        df['BodySite'] = df['SampleType'].str.strip().str.title()

        # Create binary health status indicators
        df['is_diabetic'] = (df['FPG_class'] == 'Diabetes').astype(int)
        df['is_prediabetic'] = (df['FPG_class'] == 'Prediabetes').astype(int)
        df['is_normal'] = (df['FPG_class'] == 'Normal').astype(int)

        # Insulin resistance binary (IS=0, IR=1, Unknown=NaN)
        df['insulin_resistant'] = df['IRIS'].map({'IR': 1, 'IS': 0, 'Unknown': np.nan})

        # Sort by subject and body site for easier analysis
        df = df.sort_values(['SubjectID', 'BodySite']).reset_index(drop=True)

        return df

    def create_subject_summary(self):
        """Create subject-level summary with multi-site information"""
        if self.integrated_df is None:
            raise ValueError("Must run integrate_datasets() first")

        # Group by subject
        subject_summary = self.integrated_df.groupby('SubjectID').agg({
            'SampleID': 'count',  # Number of samples per subject
            'BodySite': lambda x: ', '.join(sorted(x.unique())),  # Body sites sampled
            'FPG_class': 'first',  # Clinical status (same for all samples)
            'Gender': 'first',
            'BMI': 'first',
            'Adj.age': 'first',
            'insulin_resistant': 'first'
        }).rename(columns={'SampleID': 'num_samples', 'BodySite': 'body_sites_sampled'})

        print(f"\n📋 Subject Summary Statistics:")
        print(f"  • Average samples per subject: {subject_summary['num_samples'].mean():.1f}")
        print(f"  • Subjects with 4+ body sites: {(subject_summary['num_samples'] >= 4).sum()}")

        return subject_summary

    def get_cytokine_features(self):
        """Extract cytokine feature names"""
        # Cytokines are all columns except metadata
        metadata_cols = ['SampleID', 'Plate', 'CollectionDate', 'CL1', 'CL2', 'CL3', 'CL4']
        cytokine_cols = [col for col in self.cytokine_df.columns if col not in metadata_cols]
        return cytokine_cols

    def save_integrated_data(self, output_path):
        """Save the integrated dataset"""
        if self.integrated_df is None:
            raise ValueError("Must run integrate_datasets() first")

        output_file = Path(output_path) / 'integrated_data.csv'
        self.integrated_df.to_csv(output_file, index=False)
        print(f"\n💾 Saved integrated data to: {output_file}")

        # Also save cytokine feature list
        cytokine_features = self.get_cytokine_features()
        feature_file = Path(output_path) / 'cytokine_features.txt'
        with open(feature_file, 'w') as f:
            f.write('\n'.join(cytokine_features))
        print(f"💾 Saved {len(cytokine_features)} cytokine features to: {feature_file}")

        return output_file


def main():
    """Run the data integration pipeline"""
    print("=" * 70)
    print("  TRACK 3: MICROBIOME-CYTOKINE DATA INTEGRATION")
    print("  Graph-Based Host-Microbiome Network Discovery")
    print("=" * 70)

    # Initialize integrator
    raw_data_path = Path(__file__).parent.parent.parent / 'Raw Data'
    output_path = Path(__file__).parent.parent / 'data'
    output_path.mkdir(exist_ok=True)

    integrator = DataIntegrator(raw_data_path)

    # Load and validate data
    integrator.load_data()

    # Integrate datasets
    integrated_df = integrator.integrate_datasets()

    # Create subject summary
    subject_summary = integrator.create_subject_summary()
    subject_summary.to_csv(output_path / 'subject_summary.csv')

    # Save integrated data
    integrator.save_integrated_data(output_path)

    print("\n✅ Data integration complete!")
    print(f"   Final dataset: {len(integrated_df)} samples × {len(integrated_df.columns)} features")
    print(f"   Cytokines: {len(integrator.get_cytokine_features())} immune markers")
    print(f"   Body sites: {integrated_df['BodySite'].nunique()}")
    print(f"   Subjects: {integrated_df['SubjectID'].nunique()}")
    print("=" * 70)


if __name__ == "__main__":
    main()
