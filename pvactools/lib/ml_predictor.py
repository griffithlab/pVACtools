# --------------------------------------------------------------------------------------------------
# Script: ml_predictor.py
# Description: ML prediction module for pVACtools that merges immuno pipeline output files 
#              and performs ML-based neoantigen evaluation predictions.
# --------------------------------------------------------------------------------------------------

import argparse
import os
import pandas as pd
import joblib
import pickle
import re
import numpy as np
from pathlib import Path
from pvactools.lib.run_utils import nonnegative_int_or_none


def merge_and_prepare_data(class1_aggregated_path, class1_all_epitopes_path, class2_aggregated_path):
    """
    Merge the three input files and prepare data for ML prediction.
    
    Args:
        class1_aggregated_path (str): Path to MHC Class I aggregated epitopes file
        class1_all_epitopes_path (str): Path to MHC Class I all epitopes file  
        class2_aggregated_path (str): Path to MHC Class II aggregated epitopes file
        
    Returns:
        pd.DataFrame: Prepared data ready for ML prediction
    """
    print("Reading input files...")
    
    # --- Columns to read from input files ---
    mhc1_agg_columns = [
        'ID', 'Index', 'Best Peptide', 'IC50 MT', 'IC50 WT', '%ile MT', '%ile WT',
        'Allele', 'Allele Expr', 'DNA VAF', 'TSL', 'Num Passing Peptides', 
        'Pos', 'Prob Pos', 'RNA Depth', 'RNA Expr', 'RNA VAF', 
        'Ref Match', 'Evaluation'
    ]
    mhc2_agg_columns = [
        'ID', '%ile MT', '%ile WT', 'IC50 MT', 'IC50 WT'
    ]
    mhc1_allepi_columns = [
        'Index', 'MT Epitope Seq', 'HLA Allele', 'Gene of Interest', 
        'Corresponding Fold Change', 'Variant Type', 'Best MT IC50 Score', 
        'Best MT Percentile', 'Corresponding WT IC50 Score', 
        'Corresponding WT Percentile', 'Biotype', 'cysteine_count'
    ]
    predictor_columns = [
        'MHCflurry MT IC50 Score',
        'MHCflurry MT Percentile',
        'MHCflurry WT IC50 Score',
        'MHCflurry WT Percentile',
        'MHCflurryEL Presentation MT Percentile',
        'MHCflurryEL Presentation MT Score',
        'MHCflurryEL Presentation WT Percentile',
        'MHCflurryEL Presentation WT Score',
        'MHCflurryEL Processing MT Score',
        'MHCflurryEL Processing WT Score',
        'MHCnuggetsI MT IC50 Score',
        'MHCnuggetsI MT Percentile',
        'MHCnuggetsI WT IC50 Score',
        'MHCnuggetsI WT Percentile',
        'Median Fold Change',
        'NetMHC MT IC50 Score',
        'NetMHC MT Percentile',
        'NetMHC WT IC50 Score',
        'NetMHC WT Percentile',
        'NetMHCcons MT IC50 Score',
        'NetMHCcons MT Percentile',
        'NetMHCcons WT IC50 Score',
        'NetMHCcons WT Percentile',
        'NetMHCpan MT IC50 Score',
        'NetMHCpan MT Percentile',
        'NetMHCpan WT IC50 Score',
        'NetMHCpan WT Percentile',
        'NetMHCpanEL MT Presentation Score',
        'NetMHCpanEL MT Percentile',
        'NetMHCpanEL WT Presentation Score',
        'NetMHCpanEL WT Percentile',
        'Peptide Length',
        'PickPocket MT IC50 Score',
        'PickPocket MT Percentile',
        'PickPocket WT IC50 Score',
        'PickPocket WT Percentile',
        'SMM MT IC50 Score',
        'SMM MT Percentile',
        'SMM WT IC50 Score',
        'SMM WT Percentile',
        'SMMPMBEC MT IC50 Score',
        'SMMPMBEC MT Percentile',
        'SMMPMBEC WT IC50 Score',
        'SMMPMBEC WT Percentile'
    ]
    
    # Helper function to get available and missing columns from a file
    def get_column_info(file_path, requested_columns):
        """Get available and missing columns from the file."""
        available_cols = pd.read_csv(file_path, sep='\t', nrows=0).columns.tolist()
        filtered_cols = [col for col in requested_columns if col in available_cols]
        missing_cols = [col for col in requested_columns if col not in available_cols]
        if missing_cols:
            print(f"Caution: The following columns are missing in {file_path} and will be filled with NA: {missing_cols}. Highly recommend running pvacseq with the relevant feature enabled for accurate ML predictions.")
        return filtered_cols, missing_cols, available_cols
    
    # Helper function to add missing columns with NaN values
    def add_missing_columns(df, missing_cols):
        """Add missing columns filled with NaN for later missingness encoding."""
        if missing_cols:
            for col in missing_cols:
                df[col] = np.nan
        return df
    
    # --- Read the three input files ---
    # Get available and missing columns for each file
    mhc1_agg_cols_available, mhc1_agg_cols_missing, mhc1_agg_original_cols = get_column_info(class1_aggregated_path, mhc1_agg_columns)
    mhc1_agg_df = pd.read_csv(class1_aggregated_path, sep='\t', na_values=["NA", "NaN", ""], keep_default_na=False, usecols=mhc1_agg_cols_available)
    mhc1_agg_df = add_missing_columns(mhc1_agg_df, mhc1_agg_cols_missing)

    mhc1_allepi_input_columns = mhc1_allepi_columns + predictor_columns
    mhc1_allepi_cols_available, mhc1_allepi_cols_missing, mhc1_allepi_original_cols = get_column_info(class1_all_epitopes_path, mhc1_allepi_input_columns)
    extra_columns = [col for col in mhc1_allepi_original_cols if col not in mhc1_allepi_input_columns]
    if extra_columns:
        print(f"Warning: Extra columns in {class1_all_epitopes_path} are not used for ML predictions: {', '.join(extra_columns)}")
    mhc1_allepi_df = pd.read_csv(class1_all_epitopes_path, sep='\t', na_values=["NA", "NaN", ""], keep_default_na=False, usecols=mhc1_allepi_cols_available)
    mhc1_allepi_df = add_missing_columns(mhc1_allepi_df, mhc1_allepi_cols_missing)
    
    mhc2_agg_cols_available, mhc2_agg_cols_missing, mhc2_agg_original_cols = get_column_info(class2_aggregated_path, mhc2_agg_columns)
    mhc2_agg_df = pd.read_csv(class2_aggregated_path, sep='\t', na_values=["NA", "NaN", ""], keep_default_na=False, usecols=mhc2_agg_cols_available)
    mhc2_agg_df = add_missing_columns(mhc2_agg_df, mhc2_agg_cols_missing)
    
        # Rename columns in mhc1_agg_df
    mhc1_agg_df.rename(columns={ 
        "IC50 MT": "IC50 MT class1", 
        "IC50 WT": "IC50 WT class1", 
        "%ile MT": "%ile MT class1", 
        "%ile WT": "%ile WT class1"
    }, inplace=True)

    # Rename columns in mhc2_agg_df
    mhc2_agg_df.rename(columns={
        "IC50 MT": "IC50 MT class2", 
        "IC50 WT": "IC50 WT class2", 
        "%ile MT": "%ile MT class2", 
        "%ile WT": "%ile WT class2"
    }, inplace=True)
    
    # Compare the number of rows
    if mhc1_agg_df.shape[0] != mhc2_agg_df.shape[0]:
        print("Warning: Class 1 aggregated file DOES NOT have the same number of rows as Class 2 aggregated file.\n May cause \"NA\" in ML predictions.")

    # --- Merge class 1 and class 2 aggregated dataframes ---
    merged_df = pd.merge(mhc1_agg_df, mhc2_agg_df, on="ID")

    # Perform an inner join with mhc1_allepi_df on the specified columns ---
    merged_all = pd.merge(
        merged_df,
        mhc1_allepi_df,
        how='inner',
        left_on=['Index', 'Best Peptide', 'Allele'],
        right_on=['Index', 'MT Epitope Seq', 'HLA Allele']
    )

    # --- Transformations ---
    # NOTE: Pos may take form "#-#" or "#,#", so we need to extract the first integer
    # NOTE: the "#-#" format is from older version of pVACtools that I encountered during training the model, it might not be needed anymore
    # Note: Pos column will exist (either from file or added with NA)
    if merged_all["Pos"].dtype == "object":
        # Extract the first integer (handles formats like "5", "5-10", "5,10", etc.)
        # Handle NA values: pd.NA values will become "<NA>" string, which won't match regex
        # This is fine - they'll become NaN after extraction, then stay as NaN/NA through conversions
        # Convert to string, extract first integer pattern
        pos_extracted = merged_all["Pos"].astype(str).str.extract(r"^(\d+)")
        # Preserve missing or unparseable positions for row validation.
        merged_all["Pos"] = pd.to_numeric(pos_extracted[0], errors="coerce")
        # Convert Pos to float64 for missingness encoding.
        merged_all['Pos'] = merged_all['Pos'].astype(float)
    else:
        # If already numeric, just ensure it's float64 (preserves NaN/NA as NaN)
        merged_all['Pos'] = merged_all['Pos'].astype(float)

    # NOTE: Prob Pos may take form "#,#", so we need to extract the first integer
    # NOTE: these formats might also be from older version of pVACtools 
    # NOTE: Prob Pos column will exist (either from file or added with NA)
    merged_all["Prob Pos"] = (
        merged_all["Prob Pos"]
        .fillna("0")  # Replace NaN with "0"
        .astype(str)  # Ensure all values are strings
        .str.split(",")  # Split by commas
        .apply(lambda x: int(float(x[0])) if x[0].replace('.', '', 1).isdigit() else 0)  # Handle floats and integers
    )

    # Create a new column `Prob.match` based on whether the integer(s) in `Prob.Pos` match the value in the `Pos` column
    # Note: Both Pos and Prob Pos columns will exist (either from file or added with NA)
    merged_all["Prob match"] = merged_all.apply(
        lambda row: "True" if pd.notna(row["Pos"]) and row["Pos"] in [int(x) for x in str(row["Prob Pos"]).split(",") if x.replace('.', '', 1).isdigit()] else "False",
        axis=1
    )
    
    # If they are currently strings "True"/"False", convert them:
    merged_all['Prob match'] = merged_all['Prob match'].map({'True': True, 'False': False}).astype(bool)
    
    # Note: Gene of Interest column will exist (either from file or added with NA)
    # Handle NA values by converting them to False
    merged_all['Gene of Interest'] = merged_all['Gene of Interest'].fillna('False').map(
        {True: True, False: False, 'True': True, 'False': False}
    )
    
    # Replace NA in TSL with 6, change into int (updated to match merge_data_predict_ml.py)
    # Note: TSL column will exist (either from file or added with NA)
    # Handle "Not Supported" and other non-numeric values by converting them to 6 (default)
    def convert_tsl_to_int(value):
        if pd.isna(value):
            return 6
        if isinstance(value, str) and value.lower() in ['not supported', 'na', 'n/a', '']:
            return 6
        try:
            return int(float(value))
        except (ValueError, TypeError, OverflowError):
            return 6
    
    merged_all["TSL"] = merged_all["TSL"].apply(convert_tsl_to_int).astype(int)

    # --- Rename columns for pvactools v7, otherwise I will need to retrain the model to use new column names (will do this in the future) ---
    rename_map_v7 = {
        "NetMHCpanEL MT Presentation Score": "NetMHCpanEL MT IC50 Score",
        "NetMHCpanEL WT Presentation Score": "NetMHCpanEL WT IC50 Score"
    }
    merged_all = merged_all.rename(columns=rename_map_v7)

    # --- Drop the redundant columns ---
    merged_all = merged_all.drop(columns=["Index", "MT Epitope Seq", "HLA Allele", 'Best Peptide', 'Allele'])

    return merged_all

def _get_default_artifacts_dir():
    """
    Get the path to the default ML model artifacts directory included in the pvactools package.
    
    Returns:
        str: Path to the artifacts directory
    """
    base_dir = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '..'))
    artifacts_dir = os.path.join(base_dir, 'supporting_files', 'ml_model_artifacts')
    return artifacts_dir

def _resolve_artifact_paths(model_artifacts_path=None):
    """
    Resolve standard artifact file paths inside the provided artifacts directory.
    If no path is provided, uses the default artifacts directory from the package.

    Expected filenames:
      - random_forest_ds_pvactools7.2.joblib
      - label_encoders_numpy126.pkl
    
    Args:
        model_artifacts_path (str, optional): Path to artifacts directory. If None, uses default package location.
    """
    if model_artifacts_path is None:
        artifacts_dir = _get_default_artifacts_dir()
    else:
        artifacts_dir = model_artifacts_path
    artifacts_dir = Path(artifacts_dir)
    model_path = artifacts_dir / 'random_forest_ds_pvactools7.2.joblib'
    encoders_path = artifacts_dir / 'label_encoders_numpy126.pkl'
    return str(model_path), str(encoders_path)

def clean_and_impute_data(merged_all, model_artifacts_path):
    """
    Encode categories and missingness, fill supported nulls with -1, and skip invalid rows.
    
    Args:
        merged_all (pd.DataFrame): Merged data from merge_and_prepare_data
        model_artifacts_path (str): Path to the model artifacts directory
        
    Returns:
        pd.DataFrame: Encoded rows ready for prediction; invalid rows are omitted
    """
    print("Loading ML model artifacts...")
    merged_all = merged_all.reset_index(drop=True)
    
    # Load the model's feature order and saved label encoders.
    model_path, label_encoders_path = _resolve_artifact_paths(model_artifacts_path)
    bundle = joblib.load(model_path)
    with open(label_encoders_path, "rb") as f:
        label_encoders = pickle.load(f)

    indicators = ["WT_missing", "MT_missing", "RNA_missing"]
    features = bundle["feature_order"]
    if len(features) != 75 or len(set(features)) != 75 or not set(indicators).issubset(features):
        raise ValueError("Require the 75-feature Strategy 2 model, including its three indicators.")
    if set(indicators).intersection(merged_all.columns):
        raise ValueError("Provide raw predictors, before missingness encoding.")
    raw_features = [c for c in features if c not in indicators]
    X = merged_all.reindex(columns=raw_features).copy().replace(
        r"(?i)^\s*(?:na|n/a|nan|null|none|<na>)?\s*$", np.nan, regex=True)
    invalid = pd.Series(False, index=X.index)

    # Apply the training encoders, preserving missing cells until flags are set.
    if set(label_encoders) != set(bundle["category_maps"]):
        raise ValueError("Label encoder columns do not match the model's category maps.")
    for column, encoder in label_encoders.items():
        mapping = {value: i for i, value in enumerate(encoder.classes_)}
        if mapping != bundle["category_maps"][column]:
            raise ValueError(f"Label encoder mapping disagrees with the model for {column}.")
        observed = X[column].isin(encoder.classes_)
        invalid |= X[column].notna() & ~observed
        values = X.loc[observed, column]
        encoded = pd.Series(np.nan, index=X.index)
        if observed.any():
            encoded.loc[observed] = encoder.transform(values)
        X[column] = encoded
    for column in ["Ref Match", "Prob match", "Gene of Interest"]:
        encoded = X[column].map({True: 1, False: 0, "True": 1, "False": 0, "true": 1, "false": 0})
        invalid |= X[column].notna() & encoded.isna()
        X[column] = encoded
    numeric = X.apply(pd.to_numeric, errors="coerce")
    invalid |= (X.notna() & numeric.isna()).any(axis=1)
    X = numeric
    # Group all WT/MT model predictors by name, regardless of whether they were
    # missing during training. Fold changes depend on WT predictions.
    groups = {
        "WT_missing": [c for c in X if "WT" in c.split() or re.fullmatch(r"(?:Corresponding|Median) Fold Change", c)],
        "MT_missing": [c for c in X if "MT" in c.split()],
        "RNA_missing": [c for c in X if re.fullmatch(r"RNA (?:VAF|Depth)|Allele Expr", c)],
    }
    affected = [c for group in groups.values() for c in group] + ["Pos"]
    invalid |= X[affected].le(-1).any(axis=1)
    missing = X.isna()
    for indicator, columns in groups.items():
        X[indicator] = missing[columns].any(axis=1).astype(int)
    unsupported = [c for c in raw_features if c not in affected]
    invalid |= missing[unsupported].any(axis=1)
    invalid |= missing["Pos"] & X["WT_missing"].eq(0)
    X[affected] = X[affected].fillna(-1)
    X = X[features]
    invalid |= ~np.isfinite(X.to_numpy(dtype=float)).all(axis=1)
    if invalid.any():
        print(f"Skipping ML predictions for {invalid.sum()} row(s) with invalid or unsupported missing predictors; ML Prediction (score) will be blank.")

    post_imputed_data = pd.concat([
        merged_all[["ID", "Evaluation"]].reset_index(drop=True), X.reset_index(drop=True)
    ], axis=1)
    
    return post_imputed_data.loc[~invalid].reset_index(drop=True)

def make_ml_predictions(post_imputed_data, model_artifacts_path, ml_threshold_accept=0.55, ml_threshold_reject=0.30):
    """
    Make ML predictions using the trained model.
    
    Args:
        post_imputed_data (pd.DataFrame): Encoded data with missingness indicators
        model_path (str): Path to the trained ML model
        ml_threshold_accept (float): Threshold for Accept predictions (default: 0.55)
        ml_threshold_reject (float): Threshold for Reject predictions (default: 0.30)
        
    Returns:
        pd.DataFrame: Data with ML predictions added
    """
    print("Loading ML model and making predictions...")
    
    # Load the trained Random Forest model
    model_path, _encoders_path = _resolve_artifact_paths(model_artifacts_path)
    bundle = joblib.load(model_path)
    rf_model = bundle["model"]

    # Prepare data for prediction
    # If 'ID' or 'Evaluation' are in post_imputed_data, drop them for prediction
    predict_cols = bundle["feature_order"]

    # Predict in batches, splitting failures to isolate rows the model cannot score.
    rf_pred = np.full(len(post_imputed_data), np.nan)
    def predict_rows(start, stop):
        if start == stop:
            return
        try:
            scores = rf_model.predict_proba(post_imputed_data.iloc[start:stop][predict_cols])[:, 1]
            rf_pred[start:stop] = np.where(np.isfinite(scores), scores, np.nan)
        except Exception:
            if stop - start > 1:
                middle = (start + stop) // 2
                predict_rows(start, middle)
                predict_rows(middle, stop)
    predict_rows(0, len(post_imputed_data))
    if np.isnan(rf_pred).any():
        print(f"Unable to score {np.isnan(rf_pred).sum()} row(s) with the ML model; ML Prediction (score) will be blank.")

    # Add predictions to DataFrame
    post_imputed_data['Accept_pred_prob'] = rf_pred
    post_imputed_data['Evaluation_pred'] = np.where(
        post_imputed_data['Accept_pred_prob'].isna(), "Pending", # Set to "Pending" if the ML model is unable to make a prediction due to missing data
        np.where(
            post_imputed_data['Accept_pred_prob'] > ml_threshold_accept, "Accept",
            np.where(
                post_imputed_data['Accept_pred_prob'] >= ml_threshold_reject, "Review", "Reject" # keep "Review" as "Review", change to Pending in a later step
            )
        )
    )
    
    return post_imputed_data

def create_final_output(post_imputed_data, original_agg_file_path, output_dir, sample_name, ml_accept_limit=20):
    """
    Create the final output file with ML predictions.
    
    Args:
        post_imputed_data (pd.DataFrame): Data with ML predictions
        original_agg_file_path (str): Path to original aggregated file
        output_dir (str): Output directory for results
        sample_name (str): Sample name for output file
        ml_accept_limit (int or None): Maximum preselected Accept candidates (default: 20).
            Use None to preselect all predicted Accept candidates or 0 to preselect zero.
        
    Returns:
        str: Path to the final output file
    """
    if ml_accept_limit is not None and ml_accept_limit < 0:
        raise ValueError("ml_accept_limit must be a nonnegative integer or None.")
    print("Creating final output file...")
    
    # 1) Read original aggregated file as pure text, preserving None/empty values
    orig_df = pd.read_csv(original_agg_file_path, sep="\t", dtype=str, keep_default_na=False, na_values=[])
    original_columns = list(orig_df.columns)
    
    # We know we will replace 'Evaluation', so treat everything else as "must preserve"
    cols_to_preserve = [c for c in original_columns if c != "Evaluation"]
    
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    # 2) Merge in ML predictions
    #    Work from a copy that drops the old Evaluation column
    base_df = orig_df.drop(columns=["Evaluation"])
    merged_df = base_df.merge(
        post_imputed_data[['ID', 'Evaluation_pred', 'Accept_pred_prob']], 
        on="ID", 
        how="left"
    ).rename(columns={'Evaluation_pred': 'Evaluation'})
    # Fill missing evaluations from unmatched IDs as Pending
    merged_df['Evaluation'] = merged_df['Evaluation'].fillna('Pending')

    # Conditionally set ML Prediction (score) based on Evaluation_pred
    # Skipped, unmatched, or unscorable rows have a blank ML score and Pending evaluation.
    merged_df['ML Prediction (score)'] = merged_df.apply(
        lambda row: "" if (pd.isna(row['Evaluation']) or row['Evaluation'] == "Pending" or pd.isna(row['Accept_pred_prob']))
        else str(row['Evaluation']) + " (" + str(round(row['Accept_pred_prob'], 2)) + ")", 
        axis=1
    )
    # Modify 'Review' to 'Pending' in Evaluation column
    merged_df.loc[merged_df['Evaluation'] == 'Review', 'Evaluation'] = 'Pending'
    if ml_accept_limit is not None:
        # Rank full-precision scores without changing report order or model labels.
        accepted = merged_df.loc[merged_df['Evaluation'] == 'Accept'].sort_values(
            'Accept_pred_prob', ascending=False, kind='stable')
        merged_df.loc[accepted.index[ml_accept_limit:], 'Evaluation'] = 'Pending'
    final_df = merged_df.drop(columns=['Accept_pred_prob'])
    
    final_df[cols_to_preserve] = orig_df[cols_to_preserve]
    
    # Save output file
    output_file = os.path.join(output_dir, f"{sample_name}.MHC_I.all_epitopes.aggregated.ML_predict.tsv")

    final_df.to_csv(output_file, float_format='%.3f', sep="\t", index=False, na_rep="NA")
    
    print(f"ML predictions saved to: {output_file}")
    return output_file

def run_ml_predictions(class1_aggregated_path, class1_all_epitopes_path, class2_aggregated_path, model_artifacts_path=None, output_dir=None, sample_name=None, ml_threshold_accept=0.55, ml_threshold_reject=0.30, ml_accept_limit=20):
    """
    Main function to run ML predictions on pVACtools output files.
    
    Args:
        class1_aggregated_path (str): Path to MHC Class I aggregated epitopes file
        class1_all_epitopes_path (str): Path to MHC Class I all epitopes file
        class2_aggregated_path (str): Path to MHC Class II aggregated epitopes file
        model_artifacts_path (str, optional): Path to directory containing model artifacts. 
            If None, uses the default artifacts directory from the pvactools package.
        output_dir (str, optional): Output directory for results
        sample_name (str, optional): Sample name for output file
        ml_threshold_accept (float): Threshold for Accept predictions (default: 0.55)
        ml_threshold_reject (float): Threshold for Reject predictions (default: 0.30)
        ml_accept_limit (int or None): Maximum preselected Accept candidates (default: 20).
            Use None to preselect all predicted Accept candidates or 0 to preselect zero.
        
    Returns:
        str: Path to the final output file
    """
    if ml_accept_limit is not None and ml_accept_limit < 0:
        raise ValueError("ml_accept_limit must be a nonnegative integer or None.")
    # Validate threshold parameters
    if ml_threshold_reject > ml_threshold_accept:
        raise ValueError(
            f"ml_threshold_reject ({ml_threshold_reject}) must be less than or equal to "
            f"ml_threshold_accept ({ml_threshold_accept}). Please adjust your thresholds."
        )
    
    print("Starting ML prediction pipeline...")
    
    try:
        # Step 1: Merge and prepare data
        merged_all = merge_and_prepare_data(class1_aggregated_path, class1_all_epitopes_path, class2_aggregated_path)
        
        # Step 2: Encode categories and missingness; fill missing values with -1
        post_imputed_data = clean_and_impute_data(merged_all, model_artifacts_path)
        
        # Step 3: Make ML predictions
        post_imputed_data = make_ml_predictions(post_imputed_data, model_artifacts_path, ml_threshold_accept, ml_threshold_reject)
        
        # Step 4: Create final output
        output_files = create_final_output(post_imputed_data, class1_aggregated_path, output_dir, sample_name,
                                          ml_accept_limit=ml_accept_limit)
        
        print("ML prediction pipeline completed successfully!")
        return output_files
        
    except Exception as e:
        print(f"Error in ML prediction pipeline: {str(e)}")
        raise


def define_add_ml_predictions_parser(tool='pvacseq'):
    """
    Create and return an argparse parser for the add_ml_predictions command.
    """
    parser = argparse.ArgumentParser(
        f"{tool} add_ml_predictions",
        description="Add ML-based neoantigen evaluation predictions to existing pVACseq output files.",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument(
        "class1_aggregated",
        help="Path to the MHC Class I aggregated epitopes TSV."
    )
    parser.add_argument(
        "class1_all_epitopes",
        help="Path to the MHC Class I all epitopes TSV."
    )
    parser.add_argument(
        "class2_aggregated",
        help="Path to the MHC Class II aggregated epitopes TSV."
    )
    parser.add_argument(
        "sample_name",
        help="Sample name prefix to use for the output files."
    )
    parser.add_argument(
        "--artifacts-path",
        dest="artifacts_path",
        help="Optional path to a directory containing ML model artifacts. Defaults to the package-provided artifacts."
    )
    parser.add_argument(
        "--output-dir",
        dest="output_dir",
        default=None,
        help="Directory where the ML prediction TSV should be written. Defaults to the directory containing the Class I aggregated file."
    )
    parser.add_argument(
        "--ml-threshold-accept",
        type=float,
        default=0.55,
        help="Prediction threshold for Accept predictions (default: 0.55)."
    )
    parser.add_argument(
        "--ml-threshold-reject",
        type=float,
        default=0.30,
        help="Prediction threshold for Reject predictions (default: 0.30)."
    )
    parser.add_argument(
        "--ml-accept-limit", type=nonnegative_int_or_none, default=20, metavar="N|none",
        help="Maximum candidates preselected as Accept in Evaluation, ranked by ML probability "
             "(default: 20). Use 'none' to preselect all predicted Accept candidates or 0 to preselect zero."
    )
    return parser


if __name__ == "__main__":
    parser = define_add_ml_predictions_parser(tool='ml_predictor')
    args = parser.parse_args()

    output_dir = args.output_dir if args.output_dir is not None else os.path.dirname(os.path.abspath(args.class1_aggregated))
    run_ml_predictions(
        args.class1_aggregated,
        args.class1_all_epitopes,
        args.class2_aggregated,
        args.artifacts_path,
        output_dir,
        args.sample_name,
        args.ml_threshold_accept,
        args.ml_threshold_reject,
        ml_accept_limit=args.ml_accept_limit
    )
