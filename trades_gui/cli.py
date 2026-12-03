"""Console entry point for the TRADES config GUI (Streamlit app)."""
import os
import sys

APP_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "app.py")


def main():
    from streamlit.web import cli as streamlit_cli

    sys.argv = ["streamlit", "run", APP_PATH] + sys.argv[1:]
    streamlit_cli.main()


if __name__ == "__main__":
    main()
