from pipeGEM.cli._utils import read_configs, preprocess_model
from pathlib import Path
import requests
import os


def download_github_file(github_url, local_filename=None, download_dir="."):
    """
    Download a file from GitHub repository.
    
    Args:
        github_url (str): GitHub URL to the file (blob view)
        local_filename (str, optional): Local filename. If None, uses original filename
        download_dir (str): Directory to save the file (default: current directory)
    
    Returns:
        str: Path to the downloaded file
    
    Raises:
        requests.RequestException: If download fails
        ValueError: If URL format is invalid
    """
    
    # Convert GitHub blob URL to raw URL
    if "github.com" in github_url and "/blob/" in github_url:
        raw_url = github_url.replace("github.com", "raw.githubusercontent.com").replace("/blob/", "/")
    else:
        raise ValueError("Invalid GitHub URL format. Expected format: https://github.com/user/repo/blob/branch/path")
    
    # Extract filename from URL if not provided
    if local_filename is None:
        local_filename = raw_url.split("/")[-1]
    
    # Create download directory if it doesn't exist
    download_path = Path(download_dir)
    download_path.mkdir(parents=True, exist_ok=True)
    
    # Full path for the downloaded file
    file_path = download_path / local_filename
    
    try:
        # Download the file
        response = requests.get(raw_url, stream=True)
        response.raise_for_status()  # Raise an exception for bad status codes
        
        # Write file to disk
        with open(file_path, 'wb') as f:
            for chunk in response.iter_content(chunk_size=8192):
                f.write(chunk)
        
        print(f"Successfully downloaded: {file_path}")
        return str(file_path)
        
    except requests.RequestException as e:
        raise requests.RequestException(f"Failed to download file: {e}")


if __name__ == "__main__":
    
    if (Path(__file__) / "../../model/Human-GEM.yml").is_file():
        print(f"Using exist human model in {(Path(__file__) / '../../model/Human-GEM.yml').resolve()}")
    else:
        print("Downloading template model")
        url = "https://github.com/SysBioChalmers/Human-GEM/blob/main/model/Human-GEM.yml"
        downloaded_file = download_github_file(url, download_dir=Path(__file__) / "../../model/")
        print(f"File downloaded to: {downloaded_file}")
    
    config_path = Path(__file__) / "../../configs/"
    configs = read_configs({
        "model_conf": config_path / "model.toml",
    })
    
    preprocess_model(model_conf=configs.get("model_conf"))