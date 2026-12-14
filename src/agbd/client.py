"""AlphaGenome 2 client factory. Reads the API key from .env."""
import os
from pathlib import Path

from dotenv import load_dotenv
from alphagenome.models.v2 import dna_client

ROOT = Path(__file__).resolve().parents[2]


def get_api_key() -> str:
    load_dotenv(ROOT / '.env')
    key = os.getenv('ALPHAGENOME_API_KEY') or os.getenv('alphagenome_api')
    if not key:
        raise RuntimeError('Set ALPHAGENOME_API_KEY (or alphagenome_api) in .env')
    return key


def create_model():
    return dna_client.create(get_api_key())
