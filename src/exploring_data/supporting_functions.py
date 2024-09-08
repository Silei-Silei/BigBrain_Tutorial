from PIL import Image, ImageEnhance
import matplotlib.pyplot as plt
import ipywidgets as widgets
from ipywidgets import interact
import ipyniivue as niivue


# Function to display a zoomed region of the image
def display_zoomed_image(image,zoom=1.0, x=0, y=0, contrast=1.0, brightness=1.0):
    # Adjust contrast
    enhancer_contrast = ImageEnhance.Contrast(image)
    image_contrast = enhancer_contrast.enhance(contrast)
    
    # Adjust brightness
    enhancer_brightness = ImageEnhance.Brightness(image_contrast)
    image_bright = enhancer_brightness.enhance(brightness)

    # Calculate the zoomed region
    width, height = image.size
    zoomed_width = int(width / zoom)
    zoomed_height = int(height / zoom)
    
    # Ensure x and y are within valid bounds
    x = min(max(x, 0), width - zoomed_width)
    y = min(max(y, 0), height - zoomed_height)
    
    # Crop the zoomed region
    zoomed_image = image_bright.crop((x, y, x + zoomed_width, y + zoomed_height))
    
    # Resize to original size for display
    zoomed_image = zoomed_image.resize((width, height), Image.LANCZOS)
    
    # Display the image
    plt.figure(figsize=(8, 8))
    plt.imshow(zoomed_image, cmap='gray')
    plt.axis('off')
    plt.show()



# def micro_view(filename,contrast_factor=1,brightness_factor=1):
def micro_view(filename,brightness,contrast,basic=True):
    
    # Load the .tif image
    image = Image.open(filename)

    if basic==True:
        # Adjust contrast
        enhancer_contrast = ImageEnhance.Contrast(image)
        image_contrast = enhancer_contrast.enhance(contrast)
        
        # Adjust brightness
        enhancer_brightness = ImageEnhance.Brightness(image_contrast)
        image_bright = enhancer_brightness.enhance(brightness)
        
        # Display the image
        #plt.figure(figsize=(8, 8))  # Set the figure size (optional)
        plt.imshow(image_bright)  # Display the image; use cmap='gray' for grayscale images
        plt.axis('off')  # Hide the axes
        #plt.show()

    else:
        
        # Create interactive widgets for zoom, x, y, contrast, and brightness
        interact(
            display_zoomed_image,
            image=widgets.fixed(image),
            zoom=widgets.FloatSlider(value=1.0, min=1.0, max=10.0, step=0.1, description='Zoom'),
            x=widgets.IntSlider(value=0, min=0, max=image.size[0], step=10, description='X'),
            y=widgets.IntSlider(value=0, min=0, max=image.size[1], step=10, description='Y'),
            contrast=widgets.FloatSlider(value=contrast, min=0.5, max=2.0, step=0.1, description='Contrast'),
            brightness=widgets.FloatSlider(value=brightness, min=0.5, max=2.0, step=0.1, description='Brightness')
        )

    
    return plt


def mri_view(filename):
    
    nv = niivue.AnyNiivue()
    nv.load_volumes([{"path": filename}])
    return nv

# import openslide
# import matplotlib.pyplot as plt

# def histo_view(filename,level=2)

#     # Load the SVS file
#     slide = openslide.OpenSlide(filename)
    
#     # Print basic information about the SVS file
#     print(f"Dimensions: {slide.dimensions}")
#     print(f"Number of Levels: {slide.level_count}")
#     print(f"Level Dimensions: {slide.level_dimensions}")
#     print(f"Level Downsamples: {slide.level_downsamples}")
    
#     # Choose a level to display (0 is the highest resolution, higher numbers are downsampled)
#     level = 2  # Adjust this depending on the resolution you want to view
    
#     # Get the dimensions of the selected level
#     level_dimensions = slide.level_dimensions[level]
    
#     # Read the whole image at the selected level
#     slide_region = slide.read_region((0, 0), level, level_dimensions)
    
#     # Convert the region to an RGB image (SVS images may include an alpha channel)
#     slide_rgb = slide_region.convert("RGB")
    
#     # Display the image
#     plt.figure(figsize=(10, 10))
#     plt.imshow(slide_rgb)
#     plt.axis('off')  # Hide the axes
#     plt.show()